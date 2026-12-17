import os
import re
import pandas as pd

STDOUT_FILENAME = "osprey_stdout.txt"

STDOUT_PATTERN = re.compile(
    r"sequence\s+\d+/\s+\d+\s+([A-Za-z0-9_=]+)\s+K\*\([^\)]*\):\s*([\d\.\-]+)"
)

AA_1TO3 = {
    'A': 'ALA', 'R': 'ARG', 'N': 'ASN', 'D': 'ASP', 'C': 'CYS',
    'Q': 'GLN', 'E': 'GLU', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE',
    'L': 'LEU', 'K': 'LYS', 'M': 'MET', 'F': 'PHE', 'P': 'PRO',
    'S': 'SER', 'T': 'THR', 'W': 'TRP', 'Y': 'TYR', 'V': 'VAL',
}


class StdoutParseError(Exception):
    """Raised when a residue's saved OSPREY stdout is missing or unreadable."""


def get_residue_folders(base_dir, residues=None):
    """Finds residue folders containing a saved stdout file or result files."""
    folders = set()
    if base_dir and os.path.exists(base_dir):
        for root, _, files in os.walk(base_dir):
            if STDOUT_FILENAME in files or any(
                f.endswith(".tsv") and "bbkstar_results" in f for f in files
            ):
                folders.add(root)
    if residues is not None:
        wanted = set(residues)
        folders = {f for f in folders if os.path.basename(f) in wanted}
    return sorted(folders)


def read_stdout_data(folder):
    """
    Parses <folder>/osprey_stdout.txt.
    The wild-type line is found by amino-acid name from the folder name (e.g. A38S -> SER).
    """
    residue = os.path.basename(folder)
    stdout_path = os.path.join(folder, STDOUT_FILENAME)

    if not os.path.exists(stdout_path):
        raise StdoutParseError(
            f"{residue}: no saved OSPREY stdout found at '{stdout_path}'. "
            f"The run either did not finish or its output was not saved in Step 2/3."
        )

    with open(stdout_path, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()

    if not text.strip():
        raise StdoutParseError(f"{residue}: '{stdout_path}' is empty.")

    matches = STDOUT_PATTERN.findall(text)
    if not matches:
        raise StdoutParseError(
            f"{residue}: no 'sequence N/M <SEQ> K*(...): <score>' lines found in '{stdout_path}'."
        )

    m = re.fullmatch(r"([A-Za-z])(\d+)([A-Za-z])", residue)
    if not m:
        raise StdoutParseError(
            f"{residue}: folder name is not like 'A38S', so the wild-type amino acid cannot be determined."
        )
    wt_aa = AA_1TO3.get(m.group(3).upper())
    if wt_aa is None:
        raise StdoutParseError(f"{residue}: '{m.group(3)}' is not a standard amino acid letter.")

    wt_entry = next(
        ((seq, sc) for seq, sc in matches if seq.split("=")[-1].upper() == wt_aa),
        None,
    )
    if wt_entry is None:
        raise StdoutParseError(
            f"{residue}: no wild-type line ({wt_aa}) found in '{stdout_path}', so ΔK* cannot be calculated."
        )

    wt_seq, wt_score_str = wt_entry
    wt_score = float(wt_score_str)
    wt_full = f"{wt_seq.split('=')[0]}={wt_aa}"

    seen, results = set(), []
    for seq, score_str in matches:
        mut_aa = seq.split("=")[-1].upper()
        if mut_aa in seen:
            continue
        seen.add(mut_aa)
        score = float(score_str)
        results.append({
            "WT_Full": wt_full,
            "Mutation": mut_aa,
            "Score": round(score, 3),
            "Delta": round(score - wt_score, 3),
        })
    return results


def analyze_results(base_dir, residues=None):
    """
    Called by gui.py. Returns (pivot_delta, pivot_annot, summary_df, error_msg).
    """
    folders = get_residue_folders(base_dir, residues)
    if not folders:
        return None, None, None, "No residue result folders found in output directory."

    all_rows, errors = [], []
    for folder in folders:
        try:
            all_rows.extend(read_stdout_data(folder))
        except StdoutParseError as e:
            errors.append(str(e))

    if errors:
        return None, None, None, "\n".join(errors)

    master_df = pd.DataFrame(all_rows)

    pivot_delta = master_df.pivot_table(
        index=['WT_Full'],
        columns='Mutation',
        values='Delta',
        aggfunc='first'
    ).sort_index()

    presence = master_df.pivot_table(
        index=['WT_Full'],
        columns='Mutation',
        values='Delta',
        aggfunc='count'
    ).reindex(index=pivot_delta.index, columns=pivot_delta.columns)
    
    pivot_annot = presence.apply(
        lambda col: col.apply(lambda n: col.name if pd.notna(n) and n > 0 else '')
    )

    summary_df = master_df.copy()
    summary_df['Label'] = summary_df['Mutation'] + " (" + summary_df['Score'].astype(str) + ")"
    mutation_summary = summary_df.groupby(['WT_Full'])['Label'].apply(lambda x: ', '.join(x)).reset_index()
    mutation_summary.rename(columns={'WT_Full': 'Residue Site', 'Label': 'Mutations & Log10 Scores'}, inplace=True)

    return pivot_delta, pivot_annot, mutation_summary, None
