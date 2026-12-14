import os
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

import pandas as pd
from tqdm import tqdm

# --------------------------------------------------
# 0. Entorno y resolución del binario IPSAE2
# --------------------------------------------------

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")


def resolve_ipsae2_bin(conda_env_path=None, ipsae2_bin=None):
    """Localiza el ejecutable `ipsae` desde ruta explícita, entorno Conda, CONDA_PREFIX o PATH."""
    if ipsae2_bin:
        p = Path(ipsae2_bin)
        if p.is_file():
            return str(p)
        raise FileNotFoundError(f"Binario no encontrado: {p}")

    if conda_env_path:
        p = Path(conda_env_path) / "bin" / "ipsae"
        if p.is_file():
            return str(p)
        raise FileNotFoundError(f"No se encontró `ipsae` en el entorno: {conda_env_path}")

    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        p = Path(conda_prefix) / "bin" / "ipsae"
        if p.is_file():
            return str(p)

    found = shutil.which("ipsae")
    if found:
        return found

    raise FileNotFoundError(
        "No se encontró `ipsae`. Indica `conda_env_path` o activa el entorno (`conda activate ipsae2`)."
    )


# --------------------------------------------------
# 1. Preparación de carpetas objetivo y ejecución
# --------------------------------------------------

def collect_seed_dirs(model_df, work_dir, limit=None):
    """
    Extrae carpetas de seed únicas y existentes a partir de `cif_path` (preferente)
    o `folder_path`, respetando el orden de aparición.
    """
    subset = model_df if limit is None else model_df.head(limit)
    work_path = Path(work_dir).resolve()
    seed_dirs = []
    seen = set()
    missing_count = 0

    for idx, row in subset.iterrows():
        cif_val = row.get("cif_path")
        folder_val = row.get("folder_path")

        if pd.notna(cif_val) and str(cif_val).strip():
            candidate_dir = Path(str(cif_val)).resolve().parent
        elif pd.notna(folder_val) and str(folder_val).strip():
            p = Path(str(folder_val)).resolve()
            candidate_dir = p.parent if p.is_file() else p
        else:
            missing_count += 1
            continue

        if not candidate_dir.is_dir():
            missing_count += 1
            print(f"[Aviso] Fila {idx}: carpeta inexistente -> {candidate_dir}")
            continue

        if candidate_dir not in seen:
            seen.add(candidate_dir)
            seed_dirs.append(candidate_dir)

    if missing_count:
        print(f"[Aviso] Se omitieron {missing_count} fila(s) sin carpeta válida.")

    return seed_dirs, work_path


def _run_seed_dir(task):
    """Ejecuta `ipsae` sobre una carpeta de seed desde `work_dir` hacia un TSV temporal."""
    seed_dir, work_dir_path, temp_tsv, pae_cutoff, contact_cutoff, ipsae2_bin, optional_args = task

    try:
        rel_dir = os.path.relpath(str(seed_dir), start=str(work_dir_path))
    except ValueError:
        rel_dir = str(seed_dir)

    cmd = [
        str(ipsae2_bin),
        rel_dir,
        "--pae-cutoff",
        str(pae_cutoff),
        "--contact-cutoff",
        str(contact_cutoff),
        "--output-file",
        str(temp_tsv),
    ]
    if optional_args:
        cmd.extend(optional_args)

    try:
        subprocess.run(
            cmd,
            cwd=str(work_dir_path),
            check=True,
            capture_output=True,
            text=True,
        )
        return {
            "seed_dir": str(seed_dir),
            "rel_dir": rel_dir,
            "temp_tsv": Path(temp_tsv),
            "status": "ok",
        }
    except subprocess.CalledProcessError as exc:
        err = exc.stderr.strip() if exc.stderr else str(exc)
        return {
            "seed_dir": str(seed_dir),
            "rel_dir": rel_dir,
            "temp_tsv": Path(temp_tsv),
            "status": "error",
            "error": err,
        }


def _append_tsv(temp_tsv, out_tsv, header_written):
    """Añade las filas de `temp_tsv` a `out_tsv` escribiendo la cabecera solo una vez."""
    if not temp_tsv.is_file() or temp_tsv.stat().st_size == 0:
        return header_written

    with open(temp_tsv, "r", encoding="utf-8") as src, open(out_tsv, "a", encoding="utf-8") as dst:
        is_first = True
        for line in src:
            if is_first:
                is_first = False
                if header_written:
                    continue
                header_written = True
            dst.write(line)

    return header_written


def run_ipsae2_parallel(
    model_df,
    output_tsv,
    work_dir,
    conda_env_path=None,
    ipsae2_bin=None,
    pae_cutoff=10,
    contact_cutoff=10,
    limit=None,
    max_workers=22,
    optional_args=None,
):
    """Orquesta la ejecución paralela por carpeta de seed y consolida en `output_tsv`."""
    ipsae_bin = resolve_ipsae2_bin(conda_env_path=conda_env_path, ipsae2_bin=ipsae2_bin)
    seed_dirs, work_dir_path = collect_seed_dirs(model_df=model_df, work_dir=work_dir, limit=limit)

    if not seed_dirs:
        print("No hay carpetas de seed válidas para ejecutar.")
        return []

    out_path = Path(output_tsv).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.exists():
        out_path.unlink()

    extra = list(optional_args) if optional_args else []
    errors = []
    header_written = False

    with tempfile.TemporaryDirectory(prefix="ipsae2_") as tmpdir:
        tmp_path = Path(tmpdir)
        tasks = [
            (
                seed_dir,
                work_dir_path,
                tmp_path / f"seed_{i}_{seed_dir.name}.tsv",
                pae_cutoff,
                contact_cutoff,
                ipsae_bin,
                extra,
            )
            for i, seed_dir in enumerate(seed_dirs)
        ]

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futures = [pool.submit(_run_seed_dir, t) for t in tasks]
            with tqdm(total=len(futures), desc="IPSAE2 folders") as pbar:
                for fut in as_completed(futures):
                    res = fut.result()
                    if res["status"] == "ok":
                        header_written = _append_tsv(res["temp_tsv"], out_path, header_written)
                    else:
                        errors.append(res)
                        tqdm.write(f"[Error] {res['rel_dir']}: {res['error']}")
                    res["temp_tsv"].unlink(missing_ok=True)
                    pbar.update(1)

    print(
        f"Completado: {len(tasks) - len(errors)}/{len(tasks)} carpetas OK, "
        f"{len(errors)} con error -> {out_path}"
    )
    return errors


# --------------------------------------------------
# 2. Ejecución principal
# --------------------------------------------------

conda_env_path = None
max_workers = 26
work_dir = "/DATA/Projects/03-IgAse_IgA2_Modelling/AF3_server/outs"

csv_path = "/home/gaecri/Documents/Projects/IgAses/IgAse_IgA2_modelling/analysis/AF3S_ipSAE_full_scores_HDD.csv"
output_tsv = "/home/gaecri/Documents/Projects/IgAses/IgAse_IgA2_modelling/analysis/all_ipsae2_parallel.tsv"

pae_cutoff = 10
contact_cutoff = 10
optional_args = [
    # "--group", "B+C",
    # "--all-pairs",
]

model_df = pd.read_csv(csv_path)

t0 = time.time()
print("Started:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

errors = run_ipsae2_parallel(
    model_df=model_df,
    output_tsv=output_tsv,
    work_dir=work_dir,
    conda_env_path=conda_env_path,
    pae_cutoff=pae_cutoff,
    contact_cutoff=contact_cutoff,
    limit=None,
    max_workers=max_workers,
    optional_args=optional_args,
)

elapsed = time.time() - t0
print("Finished:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
print(
    f"Total execution time: {elapsed:.2f} seconds "
    f"for {max_workers} worker threads and pae_cutoff={pae_cutoff}, contact_cutoff={contact_cutoff}"
)

with open("execution_time_ipSAE2.txt", "a", encoding="utf-8") as log_f:
    log_f.write(
        f"Total execution time: {elapsed:.2f} seconds "
        f"for {max_workers} worker threads and pae_cutoff={pae_cutoff}, contact_cutoff={contact_cutoff}\n"
    )