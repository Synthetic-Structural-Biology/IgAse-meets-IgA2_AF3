import os
import re
import json
import glob
import subprocess
import time
from datetime import datetime
from itertools import islice
from concurrent.futures import ThreadPoolExecutor, as_completed
from tqdm import tqdm

af_models = [
    "/DATA/Projects/03-IgAse_IgA2_Modelling/AF3_server/outs/IgAse_IgA2_wt_multiple_seeds_1",
    "/DATA/Projects/03-IgAse_IgA2_Modelling/AF3_server/outs/IgAse_IgA2_wt_multiple_seeds_2",
    "/DATA/Projects/03-IgAse_IgA2_Modelling/AF3_server/outs/IgAse_IgA2_wt_multiple_seeds_3",
    "/DATA/Projects/03-IgAse_IgA2_Modelling/AF3_server/outs/IgAse_IgA2_wt_multiple_seeds_4"
    ]

cif_files = [cif for i in af_models for cif in glob.glob(os.path.join(i, "**/*.cif"), recursive=False)]

# print(f"Found {len(cif_files)} mmCIF files for analysis.")

# --------------------------------------------------
# 1. Run DockQ
# --------------------------------------------------

def run_DockQ(
    model_pdb,
    reference_pdb,
    dockq_model="short",
    mapping=None,
    n_cpu=2
):

    command = [
        "DockQ",
        model_pdb,
        reference_pdb,
        f"--{dockq_model}",
        f"--n_cpu={n_cpu}",
    ]

    if mapping is not None:
        command.append(f"--mapping={mapping}")

    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"DockQ failed: {model_pdb} vs {reference_pdb}\n"
            f"{result.stderr}"
        )

    return parse_dockq_output(result.stdout)

# --------------------------------------------------
# 2. Parse DockQ output
# --------------------------------------------------

def parse_dockq_output(output):

    results = {}
    number = r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)"
    # Total DockQ
    total_match = re.search(
        rf"Total DockQ .*?:\s*{number}",
        output
    )

    if not total_match:
        raise ValueError("Could not find Total DockQ.")

    results["DockQ"] = float(total_match.group(1))

    # Per-interface metrics
    patterns = {
        "DockQ": rf"\bDockQ\s+{number}",
        "fnat": rf"\bfnat\s+{number}",
        "LRMSD": rf"\bLRMSD\s+{number}",
        "iRMSD": rf"\biRMSD\s+{number}",
    }

    for line in output.splitlines():
        if not re.match(r"\s*DockQ\s+", line):
            continue
        mapping_match = re.search(
            r"\bmapping\s+(\S+)",
            line
        )
        if not mapping_match:
            continue
        interface = mapping_match.group(1).split(":")[0]
        for metric, pattern in patterns.items():
            match = re.search(pattern, line)
            if match:
                results[f"{metric}_{interface}"] = float(
                    match.group(1)
                )

    return results

# --------------------------------------------------
# 3. Calculate one comparison
# --------------------------------------------------

def calculate_pair(task, n_cpu=1):

    model, reference = task

    try:
        metrics = run_DockQ(
            model_pdb=model,
            reference_pdb=reference,
            n_cpu=n_cpu,
            dockq_model="short"
        )
        return {
            "model": os.path.basename(model),
            "reference": os.path.basename(reference),
            "metrics": metrics,
            "status": "success"
        }

    except Exception as e:
        return {
            "model": os.path.basename(model),
            "reference": os.path.basename(reference),
            "status": "error",
            "error": str(e)
        }

# --------------------------------------------------
# 4. Generate pairwise comparisons
# --------------------------------------------------

def generate_pairs(files, directed=True):

    n = len(files)

    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            # If directed=False, calculate only one direction
            if not directed and j <= i:
                continue
            yield files[i], files[j]

# --------------------------------------------------
# 5. Parallel execution and JSONL storage
# --------------------------------------------------

def run_parallel_dockq(
    cif_files,
    output_file="dockq_results.jsonl",
    n_cpu=1,
    max_workers=8,
    batch_size=100,
    directed=True,
):

    pairs = generate_pairs(cif_files, directed=directed)

    total = (
        len(cif_files) * (len(cif_files) - 1)
        if directed
        else len(cif_files) * (len(cif_files) - 1) // 2
    )

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        with open(output_file, "a", buffering=1) as json_file:
            with tqdm(total=total, desc="DockQ calculations") as pbar:
                while True:
                    batch = list(islice(pairs, batch_size))
                    if not batch:
                        break
                    futures = [
                        executor.submit(
                            calculate_pair, 
                            pair,
                            n_cpu=n_cpu
                            )
                        for pair in batch
                    ]
                    for future in as_completed(futures):
                        result = future.result()
                        # Only the main thread writes to the file
                        json_file.write(
                            json.dumps(result) + "\n"
                        )
                        pbar.update(1)
                    # Ensure completed results are flushed to disk
                    json_file.flush()

    print(f"Results saved to: {output_file}")

# --------------------------------------------------
# Main execution
# --------------------------------------------------

"""
Recommended configuration:
- batch_size: 1000
        · Number of file pairs submitted per batch. Helps balance scheduling
        overhead against waiting for the slowest tasks at the end of each batch.
        Adjust based on dataset size and worker count.
- n_cpu: 1
        · CPU cores passed to DockQ (--n_cpu). It mainly accelerates chain-mapping
        permutations, so 1 is ideal for complexes with few chains or low symmetry.
        Consider increasing it for large, symmetric multimeric complexes with many
        possible chain permutations.
- max_workers: 8
        · Maximum number of concurrent DockQ subprocesses managed by the
        executor. A conservative default; scale up (e.g., close to available CPU
        cores minus 1-2 for the OS) if your machine has more cores and enough
        I/O throughput.
"""

n_cpu = 1
max_workers = 8

start_time = time.time()
print("Started:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

run_parallel_dockq(
    cif_files=cif_files,
    output_file="dockq_results.jsonl",
    n_cpu=n_cpu,
    max_workers=max_workers,
    batch_size=1000,
    directed=True,
)

end_time = time.time()

print("Finished:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
print(f"Total execution time: {end_time - start_time:.2f} seconds ", 
    f"for {n_cpu} CPU cores and {max_workers} worker threads"
    )

# Save execution time to a separate file
with open("execution_time_DockQ.txt", "a") as f:
    f.write(f"Total execution time: {end_time - start_time:.2f} seconds " 
            f"for {n_cpu} CPU cores and {max_workers} worker threads\n")
