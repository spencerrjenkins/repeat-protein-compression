#!/usr/bin/env python3
"""Build the frozen benchmark manifest.

The manifest is created before any tuning, and records for every sample where it
comes from, which stratum and family it belongs to, and whether it is in the
development or the test split. Families, not files, are assigned to splits, so
that no family used for tuning contributes to the final tests.

Sampling is reproducible given the database snapshot: every random choice comes
from one seeded generator, and the raw listings are cached under data/raw/.

Usage: python3 -I scripts/build_manifest.py DATA_DIR
"""
import csv
import json
import os
import random
import subprocess
import sys
import urllib.parse

SEED = 20261209
USER_AGENT = "repeat-compression-benchmark/1.0"

# Curated structures, by family. Identifiers were checked against RCSB during the
# literature review (research_notes/, repeat_protein_biology.md).
CURATED = {
    "consensus_design": "1N0R 1MJ0 2QYJ 1SVX 1NA0 4DB6 4DB8 4DB9 4DBA 5AEI",
    "amyloid_fibril": "2BEG 2LMN 2MXU 5OQV 5KK3 2N0A 6CU7 5O3L 5O3T 6QJH 6SHS 1YJP 2RNM",
    "wd40_propeller": "1TBG 1GOT 1GP2 1ERJ 2H14 2H9M 3EMH 1P22 1NEX 1VYH",
    "control_dev": "1UBQ 1CRN 2LZM 1LYZ 1MBN 5PTI",
    "collagen": "1CAG 1CGD 1BKV 1K6F 1V7H 1V4F 1QSU 1ITT 1G9W 3HR2 4GYX",
    "coiled_coil": "2ZTA 1GCL 1GK6 3TNU 2B9C 1IC2 1C1G 1AQ5 1AIK 1SFC 1FOS 1COS 2OCY 2XQH",
    "ankyrin": "1N11 1BD8 1IKN 1AWC 1WDY 1OT8 1YCS",
    "tpr": "1A17 1ELR 1ELW 1FCH 1W3B 1HH8 1E96 2Q7F 1IHG",
    "heat": "1B3U 1QGK 1IBR 1QBK 2BKU 1GCJ 1U6G 3GJX",
    "armadillo": "3BCT 2BCT 1BK5 1IAL 1EJL 1JDH 1XM9",
    "lrr": "2BNH 1DFJ 1A4Y 1YRG 1ZIW 2Z7X 3FXI 1O6V 1H6T 1XKU",
    "beta_solenoid": "1LXA 1THJ 2PEC 1TSP 1TYU 1EZG 1M8N 1DAB 1RMG 1PCL",
    "kelch_propeller": "1U6D 1ZGK 1X2R 2XN4 2VPJ 4CH9 1GOF 1GOG 1K3I",
    "other_closed": "1A50 1AG1 1A18 1BAR 1WBC 1AVU 1C3D 1DCE",
    "ig_fn3_tandem": "3B43 2NZI 1FNF 1CFB 2RIK 2RJM 2A38 1YA5 3LCY 3LPW 2J8H 1CUN 1AVR 1FNH",
    "antifreeze_analog": "1WFA 1WFB 2PNE 3BOI",
    "silk_related": "3UA0 3LR2 2K3N 2K3O",
    "capsid": "4XFX 2BUK 2MS2 1CWP 2TBV 4RHV 1OHF",
    "filament": "3J6E 3J6F 3J6G 6DPU 3JAL 3JAS 1UCU 3A5X 5WK5 6JY0",
    "ribosome": "4V9F 4V6X 6QZP 4UG0 4V88 4Y4O",
    "giant_assembly": "3J3Q 3J3Y 36ZA 9MJN 7Y7A 9FQR 8GLV 8CKB",
    "control_test": "7RSA 2CI2 1STN 2RN2 1PGA 2GB1 1BTA 1A2P 1AKE 1HRC 4HHB",
}
DEV_FAMILIES = {"consensus_design", "amyloid_fibril", "wd40_propeller", "control_dev"}
# Annotated class of a development family: excluded from the random strata.
DEV_REPEATSDB_CLASSES = ("4.4.1.1",)

# Sequence benchmark: single giant repeat proteins, by family.
SINGLE_SEQUENCES = {
    "titin": ["Q8WZ42"],
    "nebulin": ["P20929"],
    "mucin": ["Q8WXI7", "Q9HC84", "Q7Z5P9"],
    "filaggrin_like": ["P20930", "Q5D862", "Q86YZ3"],
    "ahnak": ["Q09666"],
    "spectrin_like": ["P11532", "Q8NF91"],
    "plakin": ["Q15149"],
    "ankyrin_giant": ["Q01484"],
    "silk": ["P05790", "P19837"],
    "collagen_seq": ["P02452", "P02461"],
    "egf_fibronectin": ["P02751", "P35555"],
    "usherin": ["O75445"],
}
DEV_SEQUENCE_FAMILIES = {"titin", "ankyrin_giant", "collagen_seq"}
COLLECTIONS = {
    # name: (query, family, split)
    "kw_repeat_reviewed": ("keyword:KW-0677 AND reviewed:true", "coll_repeat_reviewed", "test"),
    "kw_repeat_giant": ("keyword:KW-0677 AND length:[5000 TO *]", "coll_repeat_giant", "test"),
    "ttn_orthologs": ("gene_exact:TTN AND length:[10000 TO *]", "coll_titin_orthologs", "test"),
    "pfalciparum_3d7": ("proteome:UP000001450", "coll_lowcomplexity", "test"),
    "human_reviewed": ("proteome:UP000005640 AND reviewed:true", "coll_human", "test"),
    "ecoli_k12": ("proteome:UP000000625", "coll_control", "dev"),
    "yeast_s288c": ("proteome:UP000002311", "coll_control_test", "test"),
}


def fetch(url, data=None, tries=5):
    """Fetch a URL with the system curl, which verifies TLS against the system store."""
    cmd = ["curl", "-sS", "--fail", "-L", "-m", "300", "-A", USER_AGENT,
           "--retry", str(tries), "--retry-delay", "3"]
    if data is not None:
        cmd += ["-H", "Content-Type: application/json", "--data-binary", "@-"]
    return subprocess.run(cmd + [url], input=data, stdout=subprocess.PIPE, check=True).stdout


def repeatsdb_rows(raw_dir):
    """Download or load the complete RepeatsDB annotation table."""
    path = os.path.join(raw_dir, "repeatsdb_annotations.json")
    if os.path.exists(path):
        with open(path) as handle:
            return json.load(handle)
    rows, skip = [], 0
    while True:
        page = json.loads(fetch(
            f"https://repeatsdb.org/api/production/annotations?limit=100&skip={skip}"))
        items = page["items"]
        items = list(items.values()) if isinstance(items, dict) else items
        if not items:
            break
        for item in items:
            content = item["content"]
            chain = content["chain"]
            classes = sorted({l.get("class") or "" for l in content["loci"]
                              if l.get("type") == "region"})
            uniprot = None
            features = item.get("features_uniprot") or content.get("features_uniprot")
            if isinstance(features, dict):
                uniprot = features.get("id") or features.get("accession")
            elif isinstance(features, list) and features:
                first = features[0]
                uniprot = first.get("id") if isinstance(first, dict) else first
            rows.append({"structure": chain["structure"], "chain": chain["id"],
                         "source": chain["source"], "classes": classes, "uniprot": uniprot})
        skip += 100
        if skip >= page["count"]:
            break
    with open(path, "w") as handle:
        json.dump(rows, handle)
    return rows


def afdb_index(raw_dir):
    """Map model names to "tar:archive:offset:size" from the archive listings."""
    index = {}
    path = os.path.join(raw_dir, "afdb_index.tsv")
    if not os.path.exists(path):
        print("warning: no AlphaFold DB index; predicted stratum omitted", file=sys.stderr)
        return index
    with open(path) as handle:
        for line in handle:
            name, archive, offset, size = line.rstrip("\n").split("\t")
            index[name] = f"tar:{archive}:{offset}:{size}"
    return index


def rcsb_ids(query_nodes):
    """All entry identifiers matching an RCSB search of attribute filters."""
    body = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text",
             "parameters": {"attribute": a, "operator": o, "value": v}}
            for a, o, v in query_nodes]},
        "request_options": {"return_all_hits": True,
                            "results_content_type": ["experimental"]},
        "return_type": "entry",
    }
    out = fetch("https://search.rcsb.org/rcsbsearch/v2/query",
                data=json.dumps(body).encode())
    return [hit["identifier"] for hit in json.loads(out)["result_set"]]


def stratified_repeatsdb(rows, rng, source, per_class, exclude):
    """One row per accession per class, then a fixed number per top-level class."""
    chosen = []
    for top in ("2", "3", "4", "5"):
        pool, seen = [], set()
        for row in rows:
            if row["source"] != source:
                continue
            classes = [c for c in row["classes"] if c.startswith(top + ".")]
            if not classes or any(c.startswith(DEV_REPEATSDB_CLASSES) for c in row["classes"]):
                continue
            key = row["uniprot"] or row["structure"]
            if key in seen or row["structure"].upper() in exclude:
                continue
            seen.add(key)
            pool.append((row["structure"], classes[0]))
        pool.sort()
        rng.shuffle(pool)
        chosen.extend(pool[:per_class])
    return chosen


def main():
    data_dir = sys.argv[1]
    raw_dir = os.path.join(data_dir, "raw")
    os.makedirs(raw_dir, exist_ok=True)
    rng = random.Random(SEED)
    rows = repeatsdb_rows(raw_dir)
    print(f"RepeatsDB rows: {len(rows)}", file=sys.stderr)

    manifest = []
    used = set()

    def add(sample, kind, url, stratum, family, split):
        manifest.append({"id": sample, "kind": kind, "url": url, "stratum": stratum,
                         "family": family, "split": split})

    for family, ids in CURATED.items():
        split = "dev" if family in DEV_FAMILIES else "test"
        stratum = {"giant_assembly": "giant", "ribosome": "assembly", "filament": "assembly",
                   "capsid": "assembly", "control_dev": "control",
                   "control_test": "control"}.get(family, "repeat_curated")
        for pdb in ids.split():
            used.add(pdb)
            add(pdb, "structure", f"https://files.rcsb.org/download/{pdb}.cif.gz",
                stratum, family, split)

    # Unbiased strata. Families here are RepeatsDB class codes.
    for pdb, cls in stratified_repeatsdb(rows, rng, "RCSB/PDB", 20, used):
        pdb = pdb.upper()
        if pdb in used:
            continue
        used.add(pdb)
        add(pdb, "structure", f"https://files.rcsb.org/download/{pdb}.cif.gz",
            "repeatsdb_random_pdb", "rdb_" + ".".join(cls.split(".")[:3]), "test")

    # Predicted structures come from the official AlphaFold DB proteome archives.  A
    # separate generator keeps this stratum independent of the others.
    index = afdb_index(raw_dir)
    available = {name.split("-")[1] for name in index if name.endswith("-F1")}
    rows_in_archive = [r for r in rows if r["source"] != "AlphaFoldDB"
                       or r["structure"] in available]
    af_rng = random.Random(SEED + 1)
    for acc, cls in stratified_repeatsdb(rows_in_archive, af_rng, "AlphaFoldDB", 25, set()):
        sample = f"AF-{acc}-F1"
        add(sample, "structure", index[sample], "repeatsdb_random_afdb",
            "afdb_" + ".".join(cls.split(".")[:3]), "test")

    # Random background of the PDB, excluding anything RepeatsDB annotates.
    annotated = {r["structure"].upper() for r in rows if r["source"] == "RCSB/PDB"}
    one_entity = ("rcsb_entry_info.polymer_entity_count_protein", "equals", 1)
    no_na = ("rcsb_entry_info.polymer_entity_count_nucleic_acid", "equals", 0)
    small = ("rcsb_entry_info.deposited_atom_count", "less", 60000)
    monomers = rcsb_ids([one_entity, no_na, small,
                         ("rcsb_entry_info.deposited_polymer_entity_instance_count", "equals", 1)])
    oligomers = rcsb_ids([one_entity, no_na, small,
                          ("rcsb_entry_info.deposited_polymer_entity_instance_count",
                           "greater_or_equal", 2)])
    for name, ids, count in (("pdb_random_monomer", monomers, 30),
                             ("pdb_random_oligomer", oligomers, 40)):
        pool = sorted(set(ids) - annotated - used)
        rng.shuffle(pool)
        for index, pdb in enumerate(pool[:count]):
            used.add(pdb)
            # Unrelated random entries: each is treated as its own family.
            add(pdb, "structure", f"https://files.rcsb.org/download/{pdb}.cif.gz",
                name, f"{name}_{index:02d}", "test")

    # Sequences.
    for family, accessions in SINGLE_SEQUENCES.items():
        split = "dev" if family in DEV_SEQUENCE_FAMILIES else "test"
        for acc in accessions:
            add(acc, "sequence", f"https://rest.uniprot.org/uniprotkb/{acc}.fasta",
                "giant_repeat_protein", family, split)
    for name, (query, family, split) in COLLECTIONS.items():
        url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=" + \
              urllib.parse.quote(query)
        add(name, "sequence", url, "collection", family, split)

    path = os.path.join(data_dir, "manifest.tsv")
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    print(f"wrote {len(manifest)} samples to {path}", file=sys.stderr)


if __name__ == "__main__":
    main()
