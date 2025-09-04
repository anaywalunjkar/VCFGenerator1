import os
import re
import logging
import requests
import pandas as pd
from datetime import datetime

# Input/output locations
INPUT_FILE = r"C:\anay\scripts\VCFgenerator\Input\variants.xlsx"
OUTPUT_VCF = r"C:\anay\scripts\VCFgenerator\Output\variants.vcf"
OUTPUT_XLSX = r"C:\anay\scripts\VCFgenerator\Output\variants_with_ref_alt.xlsx"
LOG_FILE = r"C:\anay\scripts\VCFgenerator\Output\variant_caller.log"

# Configure logging
logging.basicConfig(
    filename=LOG_FILE,
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s"
)

ENSEMBL_REST = "https://rest.ensembl.org"

# === Utility Functions ===

def safe_int(value, colname, gene, hgvsc):
    try:
        return int(value)
    except Exception:
        logging.warning(f"Non-numeric {colname} for gene={gene}, hgvsc={hgvsc}: {value}")
        return None

def fetch_sequence(chrom, start, end):
    url = f"{ENSEMBL_REST}/sequence/region/human/{chrom}:{start}..{end}:1?coord_system_version=GRCh38"
    r = requests.get(url, headers={"Content-Type": "application/json"})
    if not r.ok:
        logging.error(f"Failed to fetch sequence {chrom}:{start}-{end}")
        return None
    return r.json().get("seq")

def fetch_canonical_transcript(gene):
    url = f"{ENSEMBL_REST}/lookup/symbol/homo_sapiens/{gene}?expand=1"
    r = requests.get(url, headers={"Content-Type": "application/json"})
    if not r.ok:
        logging.warning(f"Failed to fetch transcript for {gene}")
        return None, None
    data = r.json()
    for t in data.get("Transcript", []):
        if t.get("is_canonical"):
            return t.get("id"), t.get("strand")
    return None, None

# === Variant Parsing ===

def parse_variant(hgvsc, chrom, start, end, strand):
    notes = ""
    ref, alt, pos = None, None, None

    try:
        # SNV pattern
        m = re.match(r"c\.(\d+)([ACGT])>([ACGT])", hgvsc)
        if m:
            cdna_pos, ref_base, alt_base = int(m.group(1)), m.group(2), m.group(3)
            pos = start + cdna_pos - 1
            ref_seq = fetch_sequence(chrom, pos, pos)
            if ref_seq and ref_seq != ref_base:
                notes = "SNV mismatch, reference used"
                logging.warning(f"{hgvsc}: Expected {ref_base}, got {ref_seq}, using reference")
            ref, alt = ref_seq, alt_base
            return pos, ref, alt, notes

        # Deletion pattern with length
        m = re.match(r"c\.(\d+)_?(\d+)?del(\d+)?", hgvsc)
        if m:
            s, e, length = int(m.group(1)), int(m.group(2) or m.group(1)), m.group(3)
            gstart, gend = start + s - 1, start + e - 1
            seq = fetch_sequence(chrom, gstart, gend)
            if length and len(seq) != int(length):
                notes = "Deletion length mismatch"
                logging.warning(f"{hgvsc}: HGVS len={length}, ref len={len(seq)}")
            anchor = fetch_sequence(chrom, gstart - 1, gstart - 1)
            ref, alt, pos = anchor + seq, anchor, gstart - 1
            return pos, ref, alt, notes

        # Duplication pattern
        m = re.match(r"c\.(\d+)_?(\d+)?dup(\d+)?", hgvsc)
        if m:
            s, e, length = int(m.group(1)), int(m.group(2) or m.group(1)), m.group(3)
            gstart, gend = start + s - 1, start + e - 1
            seq = fetch_sequence(chrom, gstart, gend)
            if length and len(seq) != int(length):
                notes = "Duplication length mismatch"
                logging.warning(f"{hgvsc}: HGVS len={length}, ref len={len(seq)}")
            ref, alt, pos = seq, seq + seq, gstart
            return pos, ref, alt, notes

        # Insertion pattern
        m = re.match(r"c\.(\d+)_?(\d+)?ins([ACGT]+)", hgvsc)
        if m:
            s, e, ins_seq = int(m.group(1)), int(m.group(2) or m.group(1)), m.group(3)
            gpos = start + s - 1
            flank = fetch_sequence(chrom, gpos, gpos)
            ref, alt, pos = flank, flank + ins_seq, gpos
            return pos, ref, alt, notes

    except Exception as ex:
        logging.error(f"Error parsing {hgvsc}: {ex}")
        notes = "Parsing failed"
    return pos, ref, alt, notes

# === VCF Writing ===

def write_vcf(df, output_file):
    with open(output_file, "w") as vcf:
        vcf.write("##fileformat=VCFv4.2\n")
        vcf.write(f"##fileDate={datetime.now().strftime('%Y%m%d')}\n")
        vcf.write("##reference=GRCh38\n")
        vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, row in df.iterrows():
            if row["REF"] and row["ALT"]:
                info = f"GENE={row['gene']};HGVS_c={row['hgvsc']};HGVS_p={row['hgvsp']};TRANSCRIPT={row['transcript']};STRAND={row['strand']}"
                vcf.write(f"{row['chromosome']}\t{row['position']}\t.\t{row['REF']}\t{row['ALT']}\t.\tPASS\t{info}\n")

# === Main ===

def main():
    df = pd.read_excel(INPUT_FILE)
    df["REF"], df["ALT"], df["position"], df["transcript"], df["strand"], df["notes"] = "", "", "", "", "", ""

    for idx, row in df.iterrows():
        gene, hgvsc, chrom = row["gene"], str(row["hgvsc"]), row["chromosome"]
        start = safe_int(row["start"], "start", gene, hgvsc)
        end = safe_int(row["end"], "end", gene, hgvsc)

        transcript, strand = fetch_canonical_transcript(gene)
        df.at[idx, "transcript"] = transcript if transcript else ""
        df.at[idx, "strand"] = "+" if strand == 1 else ("-" if strand == -1 else "")

        if pd.notna(hgvsc) and hgvsc.lower().startswith("c.") and start and end:
            pos, ref, alt, notes = parse_variant(hgvsc, chrom, start, end, strand)
            df.at[idx, "position"] = pos
            df.at[idx, "REF"] = ref
            df.at[idx, "ALT"] = alt
            df.at[idx, "notes"] = notes
        else:
            df.at[idx, "notes"] = "Missing/invalid start/end"

    write_vcf(df, OUTPUT_VCF)
    df.to_excel(OUTPUT_XLSX, index=False)
    logging.info("Processing complete.")

if __name__ == "__main__":
    main()
