#!/usr/bin/env python3
"""
CoAIP_extract_FINAL.py
─────────────────
Extracts per-chain ipTM / PAE scores AND interface residue contacts from
AlphaFold3 outputs. Works for both:

  • Pooled mode   – multiple candidate chains (D, E, F…) screened against a
                    fixed bait (e.g. PRC2 trimer A/B/C)
  • Pairwise mode – one bait chain (A) vs one target chain (B), e.g.
                    SET variant vs histone octamer

Input files expected per prediction folder
──────────────────────────────────────────
  <output_dir>/<job_name>/
      <job_name>_data.json                       ← AF3 input JSON (sequences)
      <job_name>_summary_confidences.json        ← top-level global scores
      seed-1_sample-0/
          summary_confidences.json               ← per-sample scores
          confidences.json                       ← token-level PAE / contact_probs

Usage
─────
  # Pooled multiple bait (PRC2 screen):
  python3 AF3_extract_v1.py \\
      --mode pooled \\
      --key_csv       PRC2_pool_key.csv \\
      --output_dir    /scratch/.../PRC2_AF3_output \\
      --out_prefix    PRC2_results \\
      --bait_chains   A B C \\
      --bait_names    SET7 SUZ12 EED \\
      --contact_thresh 0.5 --window 5 --samples 5

#Pooled single bait
    python3 extract_interface_residues_eaf3.py \
        --hits_csv     EAF3_AF3_ipTM_scores.csv \
        --pool_key     EAF3_pool_key.xlsx \
        --output_dir   /lustre2/scratch/ry00555/EpigeneticMemoryPaper2026/AlphaFold3/PooledPPI/EAF3_AF3_PooledJSON_output \
        --out          EAF3_interface_residues_table.csv \
        --contact_prob_thresh 0.5 \
        --window 5 \
        --sample seed-1_sample-0


  # Pairwise (SET variants vs octamer):
  python3 AF3_extract_v1.py \\
      --mode pairwise \\
      --key_csv       SET_octamer_key.csv \\
      --output_dir    /scratch/.../SET_octamer_output \\
      --out_prefix    SET_octamer_results \\
      --bait_chains   A \\
      --bait_names    SET \\
      --contact_thresh 0.5 --window 5 --samples 1

Key CSV format
──────────────
Pooled  – no header: job_name, chainA_name, chainB_name, … (all chains in order)
Pairwise – no header: job_name, chainA_name, chainB_name, … (all chains in order)
           For SET vs octamer: job_name, SET_variant, H2A, H2A, H2B, H2B, H3.1, H3.1, H4, H4

Outputs
───────
  <out_prefix>_iptm.csv        – per-chain ipTM and global scores per sample
  <out_prefix>_contacts.csv    – interface residue contact pairs
"""

import argparse
import csv
import json
import os
import glob
import statistics


# ── Helpers ──────────────────────────────────────────────────────────────────

def load_key_csv(path):
    """Returns {job_name: [chain_name_A, chain_name_B, ...]}."""
    mapping = {}
    with open(path, newline="") as f:
        for row in csv.reader(f):
            if not row or not row[0].strip():
                continue
            job = row[0].strip().lower()
            names = [c.strip() for c in row[1:] if c.strip()]
            mapping[job] = names
    return mapping


def load_sequences(data_json_path):
    """Returns {chain_id: sequence} from AF3 input JSON."""
    with open(data_json_path) as f:
        d = json.load(f)
    out = {}
    for entry in d.get("sequences", []):
        prot = entry.get("protein", {})
        ids  = prot.get("id")
        seq  = prot.get("sequence", "")
        if ids is None:
            continue
        if isinstance(ids, str):
            ids = [ids]
        for cid in ids:
            out[cid] = seq
    return out


def window_seq(seq, resnum, window=5):
    """1-indexed resnum. Returns local context with center residue in []."""
    idx = resnum - 1
    if idx < 0 or idx >= len(seq):
        return ""
    lo = max(0, idx - window)
    hi = min(len(seq), idx + window + 1)
    return "".join(f"[{seq[i]}]" if i == idx else seq[i] for i in range(lo, hi))


def get_sample_dirs(job_path, n_samples):
    """Returns list of (sample_index, sample_dir) for existing sample dirs."""
    dirs = []
    for i in range(n_samples):
        pattern = os.path.join(job_path, f"*sample-{i}")
        matches = glob.glob(pattern)
        if matches:
            dirs.append((i, matches[0]))
    return dirs


# ── ipTM / PAE extraction ────────────────────────────────────────────────────

def extract_iptm_rows(job_name, job_path, chain_names, bait_chains,
                      n_samples, row_index):
    """
    Returns list of dicts, one per chain, with per-sample ipTM/PAE and
    global scores.
    row_index: 0-based index of the bait row in chain_pair matrices.
    """
    sample_dirs = get_sample_dirs(job_path, n_samples)

    # Per-sample chain-pair scores
    all_iptm = []   # list of lists (one per sample)
    all_pae  = []

    for i, sdir in sample_dirs:
        sc_path = os.path.join(sdir, "summary_confidences.json")
        if not os.path.exists(sc_path):
            all_iptm.append([])
            all_pae.append([])
            continue
        with open(sc_path) as f:
            sc = json.load(f)
        mat_iptm = sc.get("chain_pair_iptm", [])
        mat_pae  = sc.get("chain_pair_pae_min", [])
        row_iptm = mat_iptm[row_index] if 0 <= row_index < len(mat_iptm) else []
        row_pae  = mat_pae[row_index]  if 0 <= row_index < len(mat_pae)  else []
        all_iptm.append(row_iptm)
        all_pae.append(row_pae)

    # Global scores from top-level summary_confidences.json
    top_json = os.path.join(job_path, f"{job_name}_summary_confidences.json")
    global_iptm = "NA"
    global_rs   = "NA"
    if os.path.exists(top_json):
        with open(top_json) as f:
            top = json.load(f)
        global_iptm = top.get("iptm", "NA")
        global_rs   = top.get("ranking_score", "NA")

    # Mean / std across samples
    iptm_vals = []
    rs_vals   = []
    for _, sdir in sample_dirs:
        sc_path = os.path.join(sdir, "summary_confidences.json")
        if not os.path.exists(sc_path):
            continue
        with open(sc_path) as f:
            sc = json.load(f)
        v = sc.get("iptm")
        r = sc.get("ranking_score")
        if v is not None:
            iptm_vals.append(v)
        if r is not None:
            rs_vals.append(r)

    mean_iptm = round(statistics.mean(iptm_vals), 4)          if iptm_vals          else "NA"
    std_iptm  = round(statistics.stdev(iptm_vals), 4)         if len(iptm_vals) > 1 else "NA"
    mean_rs   = round(statistics.mean(rs_vals), 4)            if rs_vals            else "NA"
    std_rs    = round(statistics.stdev(rs_vals), 4)           if len(rs_vals) > 1   else "NA"

    rows = []
    n_samp_found = len(sample_dirs)
    for idx, chain_name in enumerate(chain_names):
        row = {
            "job_name":   job_name,
            "chain_index": idx,
            "chain_name": chain_name,
        }
        for s_idx, (sample_num, _) in enumerate(sample_dirs):
            sc = all_iptm[s_idx]
            row[f"iptm_sample-{sample_num}"] = sc[idx] if idx < len(sc) else ""
        for s_idx, (sample_num, _) in enumerate(sample_dirs):
            sc = all_pae[s_idx]
            row[f"pae_sample-{sample_num}"]  = sc[idx] if idx < len(sc) else ""
        row["global_iptm_best"]     = global_iptm
        row["ranking_score_best"]   = global_rs
        row["mean_iptm"]            = mean_iptm
        row["std_iptm"]             = std_iptm
        row["mean_ranking_score"]   = mean_rs
        row["std_ranking_score"]    = std_rs
        rows.append(row)
    return rows


# ── Contact / interface residue extraction ───────────────────────────────────

def extract_contacts(job_name, job_path, chain_names, bait_chain_ids,
                     chain_seqs, contact_thresh, window, sample_label):
    """
    Finds contacts between bait chains and all other chains.
    sample_label: e.g. 'seed-1_sample-0'
    """
    conf_path = os.path.join(job_path, sample_label, "confidences.json")
    if not os.path.exists(conf_path):
        return []

    with open(conf_path) as f:
        conf = json.load(f)

    token_chains  = conf["token_chain_ids"]
    token_res     = conf["token_res_ids"]
    contact_probs = conf["contact_probs"]
    n = len(token_chains)

    # Map chain letter → name from key CSV (index by sorted unique chain letters)
    unique_chains = []
    seen = set()
    for c in token_chains:
        if c not in seen:
            unique_chains.append(c)
            seen.add(c)
    chain_letter_to_name = {c: (chain_names[i] if i < len(chain_names) else c)
                             for i, c in enumerate(unique_chains)}

    target_chains = [c for c in unique_chains if c not in bait_chain_ids]

    rows = []
    seen_pairs = set()
    for i in range(n):
        ci = token_chains[i]
        if ci not in bait_chain_ids:
            continue
        for j in range(n):
            cj = token_chains[j]
            if cj not in target_chains:
                continue
            prob = contact_probs[i][j]
            if prob < contact_thresh:
                continue
            tres = token_res[i]
            cres = token_res[j]
            key  = (ci, tres, cj, cres)
            if key in seen_pairs:
                continue
            seen_pairs.add(key)

            bait_seq  = chain_seqs.get(ci, "")
            tgt_seq   = chain_seqs.get(cj, "")
            rows.append({
                "job_name":          job_name,
                "bait_chain":        ci,
                "bait_name":         chain_letter_to_name.get(ci, ci),
                "bait_resnum":       tres,
                "bait_resname":      bait_seq[tres - 1] if 0 < tres <= len(bait_seq) else "?",
                "bait_context":      window_seq(bait_seq, tres, window),
                "target_chain":      cj,
                "target_name":       chain_letter_to_name.get(cj, cj),
                "target_resnum":     cres,
                "target_resname":    tgt_seq[cres - 1] if 0 < cres <= len(tgt_seq) else "?",
                "target_context":    window_seq(tgt_seq, cres, window),
                "contact_prob":      round(prob, 3),
            })
    return rows


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Extract ipTM/PAE scores and interface contacts from AF3 outputs."
    )
    ap.add_argument("--mode",            choices=["pooled", "pairwise"], required=True,
                    help="pooled = multi-candidate pool; pairwise = one bait vs one target")
    ap.add_argument("--key_csv",         required=True,
                    help="CSV mapping job names to chain names (no header)")
    ap.add_argument("--output_dir",      required=True,
                    help="Directory containing AF3 output folders")
    ap.add_argument("--out_prefix",      default="AF3_results",
                    help="Prefix for output CSV files (default: AF3_results)")
    ap.add_argument("--bait_chains",     nargs="+", default=["A"],
                    help="Chain letter(s) that are the bait/query (default: A)")
    ap.add_argument("--bait_names",      nargs="+", default=None,
                    help="Display names for bait chains (same order as --bait_chains)")
    ap.add_argument("--bait_row_index",  type=int, default=1,
                    help="1-based row index of bait in chain_pair matrix (default: 1 = chain A)")
    ap.add_argument("--contact_thresh",  type=float, default=0.5,
                    help="Minimum contact_prob to report (default: 0.5)")
    ap.add_argument("--window",          type=int, default=5,
                    help="Residue context window around contact (default: 5)")
    ap.add_argument("--samples",         type=int, default=5,
                    help="Number of AF3 samples per job (default: 5; pairwise often 1)")
    ap.add_argument("--sample_for_contacts", default="seed-1_sample-0",
                    help="Which sample folder to use for contact extraction "
                         "(default: seed-1_sample-0)")
    args = ap.parse_args()

    bait_chain_ids = set(args.bait_chains)
    row_index      = args.bait_row_index - 1   # convert to 0-based

    key_map = load_key_csv(args.key_csv)
    print(f"Loaded key CSV: {len(key_map)} jobs")

    iptm_out     = args.out_prefix + "_iptm.csv"
    contacts_out = args.out_prefix + "_contacts.csv"

    all_iptm_rows    = []
    all_contact_rows = []
    missing          = []

    # Determine sample columns for header
    sample_nums = list(range(args.samples))

    for job_name, chain_names in sorted(key_map.items()):
        job_path = os.path.join(args.output_dir, job_name)
        if not os.path.isdir(job_path):
            missing.append(job_name)
            continue

        data_json = os.path.join(job_path, f"{job_name}_data.json")
        if not os.path.exists(data_json):
            print(f"  SKIP {job_name}: missing _data.json")
            missing.append(job_name)
            continue

        # ── ipTM rows ──
        try:
            rows = extract_iptm_rows(job_name, job_path, chain_names,
                                     bait_chain_ids, args.samples, row_index)
            all_iptm_rows.extend(rows)
        except Exception as e:
            print(f"  ipTM ERROR {job_name}: {e}")

        # ── Contact rows ──
        try:
            chain_seqs = load_sequences(data_json)
            rows = extract_contacts(job_name, job_path, chain_names,
                                    bait_chain_ids, chain_seqs,
                                    args.contact_thresh, args.window,
                                    args.sample_for_contacts)
            all_contact_rows.extend(rows)
            print(f"  {job_name}: {len(rows)} contacts")
        except Exception as e:
            print(f"  contact ERROR {job_name}: {e}")

    # ── Write ipTM CSV ──
    if all_iptm_rows:
        # Build header dynamically from actual sample numbers found
        sample_iptm_cols = [f"iptm_sample-{i}"  for i in sample_nums]
        sample_pae_cols  = [f"pae_sample-{i}"   for i in sample_nums]
        fieldnames = (
            ["job_name", "chain_index", "chain_name"] +
            sample_iptm_cols + sample_pae_cols +
            ["global_iptm_best", "ranking_score_best",
             "mean_iptm", "std_iptm", "mean_ranking_score", "std_ranking_score"]
        )
        with open(iptm_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
            w.writeheader()
            w.writerows(all_iptm_rows)
        print(f"\nWrote {len(all_iptm_rows)} ipTM rows → {iptm_out}")

    # ── Write contacts CSV ──
    if all_contact_rows:
        fieldnames = [
            "job_name",
            "bait_chain", "bait_name", "bait_resnum", "bait_resname", "bait_context",
            "target_chain", "target_name", "target_resnum", "target_resname", "target_context",
            "contact_prob",
        ]
        with open(contacts_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(all_contact_rows)
        print(f"Wrote {len(all_contact_rows)} contact rows → {contacts_out}")
    else:
        print("No contacts found above threshold.")

    if missing:
        print(f"\n{len(missing)} jobs missing/skipped:")
        for m in missing[:10]:
            print(f"  {m}")
        if len(missing) > 10:
            print(f"  ... and {len(missing) - 10} more")


if __name__ == "__main__":
    main()
