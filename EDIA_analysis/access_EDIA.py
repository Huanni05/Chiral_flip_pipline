import time
import requests
from urllib.parse import urlparse
import os
import csv
from tqdm import tqdm

# --- CONFIGURATION ---
API_BASE = "https://proteins.plus/api/edia_rest"
HEADERS = {
    "Accept": "application/json",
    "Content-Type": "application/json",
}
POLL_INTERVAL = 60  # Seconds to wait between checking job status
GLOBAL_DELAY = 2    # Mandatory rest between different PDB IDs
MAX_TIMEOUT = 900   # 15 minutes max wait per PDB

# Reuse TCP connection
session = requests.Session()
session.headers.update(HEADERS)

def safe_request(method, url, **kwargs):
    """Wrapper to handle rate limits (429) automatically."""
    while True:
        resp = session.request(method, url, **kwargs)
        if resp.status_code == 429:
            retry_after = int(resp.headers.get("Retry-After", 60))
            print(f"\n Rate limited. Sleeping for {retry_after}s...")
            time.sleep(retry_after)
            continue
        resp.raise_for_status()
        return resp

def normalize_job_id(job_id: str) -> str:
    if job_id.startswith("http"):
        job_id = job_id.rstrip("/")
        if job_id.startswith(f"{API_BASE}/"):
            job_id = job_id[len(f"{API_BASE}/"):]
        elif "/edia_rest/" in job_id:
            job_id = job_id.split("/edia_rest/")[-1]
    return job_id

def wait_for_results(job_id, pdb_code):
    """Polls the API until the job status is no longer 202 (Processing)."""
    start_time = time.time()
    status_url = f"{API_BASE}/{job_id}"
    
    while (time.time() - start_time) < MAX_TIMEOUT:
        resp = safe_request("GET", status_url)
        data = resp.json()
        
        status_code = data.get("status_code")
        if status_code != 202:
            if status_code not in (200, 201):
                log_line = f"Job {job_id} for {pdb_code} failed with status_code: {status_code}\n"
                with open("edia_error_log.txt", "a") as logf:
                    logf.write(log_line)
                return None
            return data

        time.sleep(POLL_INTERVAL)
    
    # Log timeout in error log
    log_line = f"Job {job_id} for {pdb_code} timed out after {MAX_TIMEOUT} seconds\n"
    # The log is opened in append ("a") mode, so it will continue to add entries to the end of the file,
    # not overwrite from the beginning. Each timeout event adds one new line at the end.
    with open("edia_timeout_log.txt", "a") as logf:
        logf.write(log_line)
    raise TimeoutError(f"Job {job_id} for {pdb_code} timed out.")

def download_result_file(url, output_dir="edia_outputs"):
    filename = os.path.basename(urlparse(url).path)
    ext = os.path.splitext(filename)[1].lower()

    # Organize files into subfolders
    if ext == ".pdb":
        output_dir = os.path.join(output_dir, "pdb_files")
    elif ext == ".csv":
        if "atomscores" in filename:
            output_dir = os.path.join(output_dir, "atom_scores")
        elif "structurescores" in filename:
            output_dir = os.path.join(output_dir, "structure_scores")

    os.makedirs(output_dir, exist_ok=True)
    out_path = os.path.join(output_dir, filename)

    resp = safe_request("GET", url)
    with open(out_path, "wb") as f:
        f.write(resp.content)
    return out_path

if __name__ == "__main__":
    edia_dir = "../Data/EDIA_analysis"
    prep_pdb_dir = "../Data/Alignment/one_chiral_flip_prep_pdbformat"
    pdb_list_path = os.path.join(edia_dir, "pdb_id_edia_list.txt")

    os.makedirs(edia_dir, exist_ok=True)

    if not os.path.isdir(prep_pdb_dir):
        print(f"Error: prep PDB folder not found: {prep_pdb_dir}")
        exit(1)

    pdb_ids = set()
    for name in os.listdir(prep_pdb_dir):
        if not name.lower().endswith(".pdb"):
            continue
        stem = os.path.splitext(name)[0]
        token = stem.split("_", 1)[0].strip().lower()
        if token:
            pdb_ids.add(token)

    sorted_ids = sorted(pdb_ids)
    with open(pdb_list_path, "w") as f:
        f.write("\n".join(sorted_ids) + "\n")
    print(f"Wrote {len(sorted_ids)} unique PDB IDs to {pdb_list_path}")

    with open(pdb_list_path, "r") as f:
        pdb_list = [line.strip() for line in f if line.strip()]

    print(f"Starting EDIA jobs for {len(pdb_list)} proteins...")
    all_keys = set(["pdb_code"])
    result_rows = []
    
    for pdb_code in tqdm(pdb_list, desc="Processing PDBs"):
        if os.path.exists("../Data/EDIA_analysis/edia_outputs/structure_scores"):
            structure_score_codes = {fname[:4].lower() for fname in os.listdir("../Data/EDIA_analysis/edia_outputs/structure_scores")}
            if pdb_code.lower() in structure_score_codes:
                print(f"Skipping {pdb_code}, results already exist.")
                continue
        try:
            payload = {"edia": {"pdbCode": pdb_code}}
            resp = safe_request("POST", API_BASE, json=payload)
            submit_data = resp.json()
            
            job_id = normalize_job_id(submit_data.get("location", ""))
            
            print(f"\nChecking {pdb_code} (Job: {job_id})...")
            final_result = wait_for_results(job_id, pdb_code)

            if final_result is None:
                continue

            row = {"pdb_code": pdb_code}
            for k, v in final_result.items():
                row[k] = str(v) if isinstance(v, (dict, list)) else v
            
            all_keys.update(row.keys())
            result_rows.append(row)

            for key in ["annotated_pdb", "structure_scores", "atom_scores"]:
                if key in final_result and final_result[key]:
                    try:
                        download_result_file(final_result[key])
                    except Exception as e:
                        print(f"   ! Download failed for {key}: {e}")
                        log_line = f"Download failed for {key} for {pdb_code}: {e}\n"
                        with open("edia_error_log.txt", "a") as logf:
                            logf.write(log_line)
            time.sleep(GLOBAL_DELAY)

        except Exception as e:
            print(f"\n Error processing {pdb_code}: {e}")
            log_line = f"Error processing {pdb_code}: {e}\n"
            with open("edia_error_log.txt", "a") as logf:
                logf.write(log_line)

    if result_rows:
        fieldnames = ["pdb_code"] + sorted(k for k in all_keys if k != "pdb_code")
        with open("edia_results.csv", "w", newline='', encoding="utf-8") as csvfile:
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(result_rows)
        print(f"\n Success! Results written to edia_results.csv")