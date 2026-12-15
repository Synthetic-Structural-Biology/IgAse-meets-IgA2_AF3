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

    cmd = [str(ipsae2_bin), rel_dir]
    if pae_cutoff is not None:
        cmd.extend(["--pae-cutoff", str(pae_cutoff)])
    if contact_cutoff is not None:
        cmd.extend(["--contact-cutoff", str(contact_cutoff)])
    cmd.extend(["--output-file", str(temp_tsv)])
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
    pae_cutoff=None,
    contact_cutoff=None,
    limit=None,
    max_workers=22,
    optional_args=None,
):
    """Run each seed folder and consolidate results; None cutoffs use ipSAE2 defaults.

    Scored type	| Scored units      	        | PAE filtering	            | d0 (Å)
    -----------------------------------------------------------------------------------------
    prot	    | amino-acid residues	        | PAE ≤ 10 Å (configurable)	| max(1, 1.24*cbrt(n0-15)-1.8)
    nuc	        | nucleotides	                | PAE ≤ 10 Å (configurable)	| 2.0
    lig	        | all ligand heavy-atom tokens	| none	                    | 2.0
    ion	        | ion tokens	                | none	                    | 2.0
    """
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


def fix_output_tsv(output_tsv, pae_cutoff=None, contact_cutoff=None):
    """Write one row per model with directional metric statistics for each chain pair.

    The cutoff labels come from the run configuration, not the per-row cutoff fields.
    """
    input_path = Path(output_tsv)
    if not input_path.is_file():
        raise FileNotFoundError(f"ipSAE2 output TSV not found: {input_path}")
    if input_path.stat().st_size == 0:
        raise ValueError(f"ipSAE2 output TSV is empty: {input_path}")

    df = pd.read_csv(input_path, sep="\t")
    metrics = {
        "ipSAE": ("ipsae12", "ipsae21"),
        "ipTM": ("native_iptm12", "native_iptm21"),
        "iPAE": ("iPAE12", "iPAE21"),
    }
    required_columns = {"model", "chn1", "chn2"}
    required_columns.update(column for pair in metrics.values() for column in pair)
    missing_columns = sorted(required_columns - set(df.columns))
    if missing_columns:
        raise ValueError(f"Required columns missing from {input_path}: {missing_columns}")
    if df[["model", "chn1", "chn2"]].isna().any().any():
        raise ValueError("The TSV contains rows with missing model or chain identifiers.")

    pairs = (
        df[["chn1", "chn2"]]
        .astype("string")
        .apply(lambda row: "-".join(sorted(row.tolist())), axis=1)
    )
    df["pair"] = pairs

    pae_label = "default" if pae_cutoff is None else str(pae_cutoff)
    contact_label = "default" if contact_cutoff is None else str(contact_cutoff)
    summary = pd.DataFrame(index=pd.Index(df["model"].drop_duplicates(), name="model"))

    for metric, source_columns in metrics.items():
        values = df.melt(
            id_vars=["model", "pair"],
            value_vars=list(source_columns),
            value_name="value",
        )
        values["value"] = pd.to_numeric(values["value"], errors="coerce")
        stats = values.groupby(["model", "pair"], sort=False, dropna=False)["value"].agg(
            ["mean", "max", "min"]
        )

        for stat in ("mean", "max", "min"):
            wide = stats[stat].unstack("pair")
            wide.columns = [
                f"{metric}_{stat}_{pair}_{pae_label}_{contact_label}"
                for pair in wide.columns
            ]
            summary = summary.join(wide, how="left")

    output_path = input_path.with_name(f"{input_path.stem}_summary.tsv")
    summary.reset_index().to_csv(output_path, sep="\t", index=False, na_rep="NA")
    print(f"Summary TSV written to: {output_path}")
    return output_path


# --------------------------------------------------
# 2. Ejecución principal
# --------------------------------------------------

conda_env_path = None
max_workers = 24
work_dir = "/DATA/Projects/03-IgAse_IgA2_Modelling/AF3_server/outs"

csv_path = "/home/gaecri/Documents/Projects/IgAses/IgAse_IgA2_modelling/analysis/AF3S_ipSAE_full_scores_HDD.csv"
output_tsv = "/home/gaecri/Documents/Projects/IgAses/IgAse_IgA2_modelling/analysis/all_ipsae2_parallel.tsv"

pae_cutoff = None
contact_cutoff = None
optional_args = [
    # "--group", "B+C",
    # "--all-pairs",
]

model_df = pd.read_csv(csv_path)

t0 = time.time()
print("Started:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

print("Running with following configuration:")
print(f"  - PAE cutoff: {pae_cutoff if pae_cutoff is not None else 'ipSAE2 default'}")
print(f"  - Contact cutoff: {contact_cutoff if contact_cutoff is not None else 'ipSAE2 default'}")
print(f"  - Optional args: {optional_args}")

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
cutoff_config = (
    f"pae_cutoff={pae_cutoff if pae_cutoff is not None else 'ipSAE2 default'}, "
    f"contact_cutoff={contact_cutoff if contact_cutoff is not None else 'ipSAE2 default'}"
)
print("Finished:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
print(
    f"Total execution time: {elapsed:.2f} seconds "
    f"for {max_workers} worker threads and {cutoff_config}"
)

with open("execution_time_ipSAE2.txt", "a", encoding="utf-8") as log_f:
    log_f.write(
        f"Total execution time: {elapsed:.2f} seconds "
        f"for {max_workers} worker threads and {cutoff_config}\n"
    )

summary_tsv = fix_output_tsv(
    output_tsv,
    pae_cutoff=pae_cutoff,
    contact_cutoff=contact_cutoff,
)
