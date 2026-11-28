#!/usr/bin/env python3
"""
Screen an NCBI `datasets summary genome ... --as-json-lines` file for
Bangladesh-origin genomes using BioSample location. Works for any bacterium.

Usage:
    python get_bd_genomes.py metadata.jsonl
    python get_bd_genomes.py metadata.jsonl --outdir OUTDIR
    python get_bd_genomes.py metadata.jsonl --complete-only
    python get_bd_genomes.py metadata.jsonl --loose
Outputs go to the current directory, prefixed with the taxon name.
"""
import argparse, json, os, re, sys
import pandas as pd

BD_PLACES = ["bangladesh","dhaka","mymensingh","chittagong","chattogram","sylhet","rajshahi",
    "khulna","barisal","barishal","rangpur","comilla","cumilla","jessore","jashore","kushtia",
    "bogura","bogra","gazipur","savar","pabna","noakhali","cox's bazar","coxs bazar","tangail",
    "netrokona","kishoreganj","faridpur","jhenaidah","sunamganj","habiganj","madhupur","gopalganj"]
BD_SUBMITTER = ["bangladesh","dhaka","icddr","mymensingh","chittagong","rajshahi","sylhet",
    "khulna","brac university","shahjalal university","jahangirnagar"]
GEO_ATTRS = {"geo_loc_name","geographic location","country","geo-loc-name",
    "collection location","location","isolation_country","region"}

pat = lambda w: re.compile(r"(?<!\w)(" + "|".join(re.escape(x) for x in w) + r")(?!\w)", re.I)
PLACE_RE, SUB_RE = pat(BD_PLACES), pat(BD_SUBMITTER)

def g(d, *path, default=""):
    for k in path:
        if not isinstance(d, dict) or k not in d:
            return default
        d = d[k]
    return d if d is not None else default

def parse(rec):
    ai = rec.get("assembly_info", {}) or {}
    bs = ai.get("biosample", {}) or {}
    attrs = {a.get("name","").lower(): a.get("value","") for a in bs.get("attributes", []) or []}
    geo_all = " | ".join(v for v in [bs.get("geo_loc_name") or ""] +
                         [attrs[k] for k in attrs if k in GEO_ATTRS] if v)
    other = " | ".join(str(x) for x in [bs.get("isolation_source",""), bs.get("host",""),
        attrs.get("isolation_source",""), attrs.get("host",""),
        attrs.get("collected_by",""), attrs.get("note","")] if x)
    return {
        "assembly_accession": rec.get("accession",""),
        "paired_accession": g(rec,"paired_accession"),
        "organism": g(rec,"organism","organism_name"),
        "strain": g(rec,"organism","infraspecific_names","strain")
                  or g(rec,"organism","infraspecific_names","isolate"),
        "assembly_level": ai.get("assembly_level",""),
        "assembly_name": ai.get("assembly_name",""),
        "total_length": g(rec,"assembly_stats","total_sequence_length"),
        "contigs": g(rec,"assembly_stats","number_of_contigs"),
        "biosample": bs.get("accession",""),
        "geo_loc_name": geo_all,
        "collection_date": bs.get("collection_date","") or attrs.get("collection_date",""),
        "host": bs.get("host","") or attrs.get("host",""),
        "isolation_source": bs.get("isolation_source","") or attrs.get("isolation_source",""),
        "submitter": ai.get("submitter","") or "",
        "biosample_owner": g(bs,"owner","name"),
        "_other_text": other,
    }

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jsonl", help="output of: datasets summary genome taxon ... --as-json-lines")
    ap.add_argument("--complete-only", action="store_true", help="keep Complete Genome assemblies only")
    ap.add_argument("--loose", action="store_true",
                    help="also match place names in isolation_source/host/note text")
    ap.add_argument("--prefix", default=None, help="output file prefix (default: from input file name)")
    ap.add_argument("--outdir", default=".", help="output directory (default: current directory)")
    a = ap.parse_args()

    p = a.prefix or re.sub(r"_meta$", "", os.path.splitext(os.path.basename(a.jsonl))[0])
    if a.complete_only:
        p += "_complete"
    os.makedirs(a.outdir, exist_ok=True)
    p = os.path.join(a.outdir, p)

    with open(a.jsonl, encoding="utf-8") as fh:
        rows = [parse(json.loads(l)) for l in fh if l.strip()]
    if not rows:
        sys.exit("No records read. Is the JSONL empty?")

    df = pd.DataFrame(rows).drop_duplicates("assembly_accession")
    print(f"Assemblies read: {len(df):,} | BioSample location filled: {(df.geo_loc_name != '').sum():,}")
    if a.complete_only:
        df = df[df.assembly_level.str.lower() == "complete genome"]
        print(f"Complete genomes: {len(df):,}")

    geo_hit = df.geo_loc_name.apply(lambda s: bool(PLACE_RE.search(s)))
    if a.loose:
        geo_hit |= df._other_text.apply(lambda s: bool(PLACE_RE.search(s)))
    sub_hit = (df.submitter + " " + df.biosample_owner).apply(lambda s: bool(SUB_RE.search(s)))

    confirmed = df[geo_hit].drop(columns="_other_text")
    sub_only = df[~geo_hit & sub_hit].drop(columns="_other_text")
    confirmed.to_csv(f"{p}_bd_confirmed.tsv", sep="\t", index=False)
    sub_only.to_csv(f"{p}_bd_submitter_only.tsv", sep="\t", index=False)
    confirmed.assembly_accession.to_csv(f"{p}_bd_accessions.txt", index=False, header=False)

    print(f"\nConfirmed Bangladesh (BioSample location): {len(confirmed):,}")
    print(f"Submitter-only (review manually):          {len(sub_only):,}")
    print(confirmed.assembly_level.value_counts().to_string())
    print(f"\nFiles written to {os.path.abspath(a.outdir)} (prefix: {os.path.basename(p)}_)")

if __name__ == "__main__":
    main()
