#!/usr/bin/env python3
"""CTS VCF pipeline driver.

Reads edit_me_before_running.yaml, builds a run folder (sample sheet, snpArcher
config, SLURM profile), reuses the pre-indexed reference, runs snpArcher, then
computes per-sample on-target depth and merges it into snpArcher's QC report.
"""
import argparse
import csv
import gzip
import os
import re
import shutil
import subprocess
import time
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from notify import RunMonitor, send_email  # noqa: E402

PIPE = Path(__file__).resolve().parent.parent
SETTINGS = PIPE / "edit_me_before_running.yaml"
SNAKEFILE = PIPE / "snpArcher" / "workflow" / "Snakefile"
TARGETS_BED = PIPE / "reference" / "targets_sorted.bed"
REF_FASTA = PIPE / "reference" / "Axo_Ref.fna"
PREPARED_REF = PIPE / "reference" / "prepared"
CONDA_PREFIX = PIPE / "conda_envs"


def die(msg):
    sys.exit(f"\nERROR: {msg}\n")


def say(msg):
    print(f"[vcf_pipeline] {msg}", flush=True)


def write_if_changed(path, text):
    """Write text to path only if it differs from what's there, so an unchanged file
    keeps its old date. Snakemake reruns on file dates (rerun-triggers: mtime): files
    rewritten at the start of every run made it rebuild the interval lists and redo
    HaplotypeCaller for every sample (2026-11-25). Returns True if the file changed."""
    path = Path(path)
    if path.exists() and path.read_text() == text:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, path)
    return True


# ---------------------------------------------------------------- settings
def load_settings():
    global TARGETS_BED, REF_FASTA, PREPARED_REF
    with open(SETTINGS) as f:
        s = yaml.safe_load(f) or {}
    # Reference files: settings override the defaults in vcf_pipeline/reference/
    if s.get("reference_fasta"):
        REF_FASTA = Path(s["reference_fasta"])
    if s.get("reference_index_dir"):
        PREPARED_REF = Path(s["reference_index_dir"])
    if s.get("targets_bed"):
        TARGETS_BED = Path(s["targets_bed"])
    for k in ["run_name", "output_root", "raw_fastq_dirs", "slurm_account", "slurm_partition"]:
        if not s.get(k):
            die(f"'{k}' is empty in {SETTINGS}")
    if not re.fullmatch(r"[A-Za-z0-9._-]+", str(s["run_name"])):
        die("run_name may only contain letters, numbers, . _ -")
    for p in [SNAKEFILE, TARGETS_BED, REF_FASTA, PIPE / "templates" / "config.yaml",
              PIPE / "templates" / "profile.yaml"]:
        if not p.exists():
            die(f"file not found: {p}")
    return s


# ---------------------------------------------------------------- metadata
def hbs_of(sample_id):
    """HBS number = leading digits of the sample ID (104935R -> 104935)."""
    m = re.match(r"\d+", sample_id)
    return m.group(0) if m else sample_id


def norm_hbs(v):
    v = str(v).strip()
    return v[:-2] if re.fullmatch(r"\d+\.0", v) else v


def load_metadata(s):
    """Return (columns, {hbs: {col: value}}) or (None, {}) if no metadata file."""
    path = s.get("metadata_file")
    if not path:
        return None, {}
    path = Path(path)
    if not path.exists():
        die(f"metadata_file not found: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        die("metadata_file must be .csv or .tsv - save the spreadsheet as CSV first")
    delim = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter=delim)
        cols = [c for c in (reader.fieldnames or [])]
        hcol = s.get("metadata_hbs_column", "HBS")
        if hcol not in cols:
            die(f"column '{hcol}' not in {path}. Columns found: {', '.join(cols)}")
        meta = {}
        for row in reader:
            key = norm_hbs(row.get(hcol, ""))
            if key:
                meta[key] = row
    return cols, meta


def write_snparcher_metadata(s, run_dir, sample_ids, meta):
    """snpArcher sample_metadata.csv (sample_id,lat,long) for the QC map, if lat/long set."""
    lat, lon = s.get("metadata_lat_column"), s.get("metadata_long_column")
    if not (meta and lat and lon):
        return None
    out = run_dir / "config" / "sample_metadata.csv"
    lines = ["sample_id,lat,long\n"]
    for sid in sample_ids:
        row = meta.get(hbs_of(sid))
        if row and row.get(lat, "").strip() and row.get(lon, "").strip():
            lines.append(f"{sid},{row[lat].strip()},{row[lon].strip()}\n")
    write_if_changed(out, "".join(lines))
    return out


# ------------------------------------------------------------ sample sheet
def collect_samples(s, quiet=False):
    """Find read pairs in raw_fastq_dirs. Returns (rows, skipped, subset_ids or None)."""
    dirs = s["raw_fastq_dirs"]
    if isinstance(dirs, str):
        dirs = [dirs]
    exclude = {str(x) for x in (s.get("exclude_samples") or [])}
    rows, skipped = [], []
    for d in dirs:
        d = Path(d)
        if not d.is_dir():
            die(f"raw FASTQ folder not found: {d}")
        for r1 in sorted(d.glob("*_R1_001.fastq.gz")):
            sample = r1.name.split("_")[0]
            if sample.lower() == "undetermined":
                continue
            if sample in exclude:
                skipped.append(sample)
                continue
            r2 = r1.with_name(r1.name.replace("_R1_001", "_R2_001", 1))
            if not r2.exists():
                if not quiet:
                    say(f"WARNING: no R2 for {r1.name}, skipping")
                continue
            if not re.fullmatch(r"[A-Za-z0-9._-]+", sample):
                die(f"sample ID '{sample}' has characters snpArcher won't accept")
            rows.append((sample, f"{r1.resolve()};{r2.resolve()}"))
    if not rows:
        die("no *_R1_001.fastq.gz files found in raw_fastq_dirs")
    keep = None
    n_sub = int(s.get("test_subset_size") or 0)
    if n_sub > 0:
        keep = pick_subset(sorted({r[0] for r in rows}), n_sub)
        rows = [r for r in rows if r[0] in keep]
    return rows, skipped, keep


def build_sample_sheet(s, out_csv):
    rows, skipped, keep = collect_samples(s)
    if keep is not None:
        write_if_changed(out_csv.parent / "test_subset_samples.txt", "\n".join(sorted(keep)) + "\n")
        say(f"TEST SUBSET: using {len(keep)} samples -> {out_csv.parent / 'test_subset_samples.txt'}")
    write_if_changed(out_csv, "sample_id,input_type,input\n"
                     + "".join(f"{sample},fastq,{inp}\n" for sample, inp in rows))
    sample_ids = sorted({r[0] for r in rows})
    # Just the IDs: joint genotyping depends on this file (snpArcher edit 1f), so it is
    # redone when samples are added or removed, but not when FASTQ folders are renamed.
    ids_file = out_csv.parent / "sample_ids.txt"
    is_new = not ids_file.exists()
    if write_if_changed(ids_file, "\n".join(sample_ids) + "\n"):
        mapfile = out_csv.parent.parent / "results" / "genomics_db" / "mapfile.txt"
        if is_new and mapfile.exists():
            # Run folder made before this file existed: if joint genotyping already used
            # exactly these samples, date the file older so nothing is redone.
            done = {l.split("\t")[0] for l in mapfile.read_text().splitlines() if l.strip()}
            if done == set(sample_ids):
                t = mapfile.stat().st_mtime - 60
                os.utime(ids_file, (t, t))
            else:
                say("sample list differs from the last joint genotyping - it will be redone")
        elif not is_new:
            say("sample list changed since the last run - joint genotyping will be redone")
    say(f"sample sheet: {len(sample_ids)} samples ({len(rows)} read pairs) -> {out_csv}")
    if skipped:
        say(f"excluded: {', '.join(sorted(set(skipped)))}")
    return sample_ids


def pick_subset(ids, n):
    """n sample IDs spread evenly through the sorted list (same input -> same picks)."""
    if n >= len(ids):
        return set(ids)
    step = len(ids) / n
    return {ids[int(i * step)] for i in range(n)}


# ----------------------------------------------------------------- configs
def put(d, key, val):
    if val is not None and val != "":
        d[key] = val


def render_config(s, run_dir, samples_csv, metadata_csv, n_samples):
    with open(PIPE / "templates" / "config.yaml") as f:
        cfg = yaml.safe_load(f)
    cfg["samples"] = str(samples_csv)
    cfg["targets_bed"] = str(TARGETS_BED)
    ref = cfg.setdefault("reference", {})
    ref["source"] = str(REF_FASTA)
    ref["name"] = ref_name(s)

    vc = cfg.setdefault("variant_calling", {})
    put(vc, "expected_coverage", s.get("expected_coverage"))
    put(vc, "ploidy", s.get("ploidy"))
    put(vc.setdefault("gatk", {}), "het_prior", s.get("het_prior"))

    cs = cfg.setdefault("callable_sites", {})
    cov = cs.setdefault("coverage", {})
    put(cov, "fraction", s.get("callable_fraction"))
    put(cov, "min_coverage", s.get("callable_min_coverage"))
    put(cov, "max_coverage", s.get("callable_max_coverage"))
    put(cs.setdefault("mappability", {}), "enabled", s.get("mappability_filter"))
    mask = bool(s.get("callable_sites_mask", False))
    cs["generate_bed_file"] = mask
    cov["enabled"] = mask
    if s.get("postprocess_module") and not mask:
        die("postprocess_module: true needs callable_sites_mask: true (it filters on that mask)")

    iv = cfg.setdefault("intervals", {})
    put(iv, "min_contig_length", s.get("min_contig_length"))
    # Chunking. Intervals are cut from the target BED (snpArcher edit 1c).
    # snpArcher makes db_scatter_factor * samples * num_gvcf_intervals joint-genotyping
    # chunks; set the factor so that number equals joint_genotyping_chunks.
    hc_chunks = int(s.get("hc_chunks_per_sample") or 1)
    jg_chunks = int(s.get("joint_genotyping_chunks") or 50)
    iv["num_gvcf_intervals"] = hc_chunks
    iv["db_scatter_factor"] = (jg_chunks + 0.5) / (n_samples * hc_chunks)
    iv["db_max_intervals_per_shard"] = 0   # no cap: a chunk holds many small targets

    mods = cfg.setdefault("modules", {})
    qc = mods.setdefault("qc", {})
    put(qc, "enabled", s.get("qc_module"))
    qc["min_depth"] = float(s.get("qc_min_sample_depth") or 0)
    pp = mods.setdefault("postprocess", {})
    put(pp, "enabled", s.get("postprocess_module"))
    filt = pp.setdefault("filtering", {})
    put(filt, "maf", s.get("postprocess_maf"))
    put(filt, "missingness", s.get("postprocess_missingness"))
    put(filt, "contig_size", s.get("postprocess_contig_size"))
    if "postprocess_exclude_scaffolds" in s:
        filt["exclude_scaffolds"] = s.get("postprocess_exclude_scaffolds") or ""

    if metadata_csv:
        cfg["sample_metadata"] = str(metadata_csv)
    else:
        cfg.pop("sample_metadata", None)

    out = run_dir / "config" / "config.yaml"
    write_if_changed(out, "# GENERATED by vcf_pipeline/run_pipeline.py - edit edit_me_before_running.yaml instead\n"
                     + yaml.safe_dump(cfg, sort_keys=False))
    return out


def render_profile(s, run_dir):
    with open(PIPE / "templates" / "profile.yaml") as f:
        prof = yaml.safe_load(f)
    dr = prof.setdefault("default-resources", {})
    dr["slurm_account"] = s["slurm_account"]
    dr["slurm_partition"] = s["slurm_partition"]
    prof["jobs"] = int(s.get("max_jobs", 100))
    prof["retries"] = int(s.get("retries", 2))
    prof["keep-going"] = True
    prof["rerun-incomplete"] = True
    prof["conda-prefix"] = str(CONDA_PREFIX)
    # Rerun on file dates only: reuses the shared pre-indexed reference, and renaming
    # raw-data folders or editing snpArcher code doesn't redo finished samples.
    # Changing an analysis setting (e.g. het_prior) therefore does NOT rerun anything
    # by itself - force it, e.g. --forcerun gatk_genotype_gvcfs (see README).
    prof["rerun-triggers"] = ["mtime"]
    prof["cluster-generic-status-cmd"] = str(PIPE / "scripts" / "slurm_status.sh")
    # templates/profile.yaml writes the pipeline folder as __PIPE__ so the repo works wherever it is cloned
    for k in ("cluster-generic-submit-cmd", "cluster-generic-cancel-cmd"):
        if isinstance(prof.get(k), str):
            prof[k] = prof[k].replace("__PIPE__", str(PIPE))
    (run_dir / "logs" / "slurm").mkdir(parents=True, exist_ok=True)   # sbatch -o target
    out = run_dir / "profile" / "config.yaml"
    write_if_changed(out, "# GENERATED by vcf_pipeline/run_pipeline.py - edit edit_me_before_running.yaml or templates/profile.yaml\n"
                     + yaml.safe_dump(prof, sort_keys=False))
    return out.parent


INDEX_SUFFIXES = [".fa.gz", ".fa.gz.fai", ".fa.gz.gzi", ".dict", ".fa.gz.sa", ".fa.gz.pac",
                  ".fa.gz.bwt", ".fa.gz.ann", ".fa.gz.amb"]


def ref_name(s):
    return str(s.get("reference_name") or "Axo")


def index_files(folder, name):
    return [folder / f"{name}{x}" for x in INDEX_SUFFIXES]


def index_complete(folder, name):
    return all(p.exists() and p.stat().st_size > 0 for p in index_files(folder, name))


def stamp_ok(name):
    """True if the saved index was built from the current reference_fasta (by size)."""
    stamp = PREPARED_REF / f"{name}.index_info.txt"
    if not stamp.exists():
        return True  # older index without a stamp - trust it, stamp it now
    for line in stamp.read_text().splitlines():
        if line.startswith("reference_size:"):
            return int(line.split(":", 1)[1]) == REF_FASTA.stat().st_size
    return True


def write_stamp(name):
    PREPARED_REF.mkdir(parents=True, exist_ok=True)
    (PREPARED_REF / f"{name}.index_info.txt").write_text(
        f"reference_fasta: {REF_FASTA}\nreference_size: {REF_FASTA.stat().st_size}\n")


def link(src, dst):
    if dst.exists() or dst.is_symlink():
        return
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def stage_reference(s, run_dir):
    """Reuse a saved index if it matches the reference; otherwise snpArcher builds one."""
    name = ref_name(s)
    dst = run_dir / "results" / "reference"
    if index_complete(dst, name):
        say("reference index already in run folder")
        return True
    if not index_complete(PREPARED_REF, name):
        say(f"no saved index for '{name}' in {PREPARED_REF} - snpArcher will build it "
            "(~17 h, one time only; it is saved for future runs)")
        return False
    if not stamp_ok(name):
        say(f"WARNING: saved index in {PREPARED_REF} was built from a different reference - "
            "building a new one (~17 h); it will replace the old index")
        return False
    if not (PREPARED_REF / f"{name}.index_info.txt").exists():
        write_stamp(name)
    dst.mkdir(parents=True, exist_ok=True)
    for src in index_files(PREPARED_REF, name):
        link(src, dst / src.name)
    # Index must look newer than the reference FASTA, or Snakemake rebuilds it
    ref_t = REF_FASTA.stat().st_mtime
    staged = index_files(dst, name)
    if min(p.stat().st_mtime for p in staged) <= ref_t:
        os.utime(staged[0], (ref_t + 10, ref_t + 10))
        for p in staged[1:]:
            os.utime(p, (ref_t + 20, ref_t + 20))
    say(f"reusing saved reference index from {PREPARED_REF}")
    return True


def save_index(s, run_dir):
    """After a run that built the index, save it so later runs skip indexing."""
    name = ref_name(s)
    src = run_dir / "results" / "reference"
    if not index_complete(src, name):
        return
    if index_complete(PREPARED_REF, name) and stamp_ok(name):
        return
    PREPARED_REF.mkdir(parents=True, exist_ok=True)
    for f in index_files(src, name):
        t = PREPARED_REF / f.name
        if t.exists():
            t.unlink()
        link(f, t)
    write_stamp(name)
    say(f"reference index saved to {PREPARED_REF} - future runs will skip indexing")


# ---------------------------------------------------------------- target BED
def contig_order(s):
    """Contig names in reference order, from a .fai if available, else FASTA headers."""
    name = ref_name(s)
    for fai in [PREPARED_REF / f"{name}.fa.gz.fai", Path(str(REF_FASTA) + ".fai")]:
        if fai.exists():
            return [line.split("\t", 1)[0] for line in open(fai) if line.strip()]
    cache = PREPARED_REF / f"{name}.contig_order.txt"
    if cache.exists() and stamp_ok(name):
        return cache.read_text().split()
    say("reading contig names from the reference FASTA (a few minutes, first run only)")
    opener = gzip.open if str(REF_FASTA).endswith(".gz") else open
    names = []
    with opener(REF_FASTA, "rt") as f:
        for line in f:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
    PREPARED_REF.mkdir(parents=True, exist_ok=True)
    cache.write_text("\n".join(names) + "\n")
    return names


def prepare_targets(s, run_dir):
    """Check the target BED matches the reference and write a reference-sorted copy."""
    global TARGETS_BED
    order = {c: i for i, c in enumerate(contig_order(s))}
    rows, missing = [], set()
    for line in open(TARGETS_BED):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        p = line.rstrip("\n").split("\t")
        if p[0] not in order:
            missing.add(p[0])
            continue
        rows.append((order[p[0]], int(p[1]), int(p[2]), line if line.endswith("\n") else line + "\n"))
    if missing:
        ex = ", ".join(sorted(missing)[:5])
        die(f"{len(missing)} contig name(s) in the target BED are not in the reference "
            f"(e.g. {ex}). The BED and reference are probably from different assemblies.")
    if not rows:
        die(f"no regions found in {TARGETS_BED}")
    sorted_rows = sorted(rows, key=lambda r: (r[0], r[1], r[2]))
    out = run_dir / "config" / "targets_sorted.bed"
    # Only rewrite when the targets change: this file is an input to the interval lists,
    # and a fresh date on it made every HaplotypeCaller job rerun (2026-11-25).
    write_if_changed(out, "".join(r[3] for r in sorted_rows))
    total = sum(r[2] - r[1] for r in rows)
    note = "already sorted" if sorted_rows == rows else "was not in reference order - sorted"
    say(f"target BED: {len(rows)} regions, {total/1e6:.1f} Mb, {note} -> {out}")
    TARGETS_BED = out


# -------------------------------------------------------------- snakemake
def run_snakemake(run_dir, profile_dir, extra, monitor=None):
    cmd = ["snakemake", "-s", str(SNAKEFILE), "-d", str(run_dir),
           "--workflow-profile", str(profile_dir)] + extra
    say("running: " + " ".join(cmd))
    if monitor is None:
        return subprocess.call(cmd)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, bufsize=1)
    for line in proc.stdout:
        sys.stdout.write(line)
        sys.stdout.flush()
        try:
            monitor.feed(line)
        except Exception as e:  # monitoring must never stop the run
            say(f"WARNING: monitor error ({e})")
    return proc.wait()


# ------------------------------------------------------------ depth summary
def find_mosdepth(run_dir):
    for base in [CONDA_PREFIX, run_dir / ".snakemake" / "conda"]:
        hits = sorted(base.glob("*/bin/mosdepth"))
        if hits:
            return str(hits[0])
    w = shutil.which("mosdepth")
    if w:
        return w
    return None


def sheet_ids(run_dir):
    """Sample IDs in this run's sample sheet (None if there is no sheet yet)."""
    sheet = run_dir / "config" / "samples.csv"
    if not sheet.exists():
        return None
    with open(sheet) as f:
        return {line.split(",")[0] for line in list(f)[1:] if line.strip()}


def run_depth(s, run_dir):
    global TARGETS_BED
    sorted_bed = run_dir / "config" / "targets_sorted.bed"
    if sorted_bed.exists():
        TARGETS_BED = sorted_bed
    bams = sorted((run_dir / "results" / "bams" / "markdup").glob("*.bam"))
    # Only this run's samples: the folder can hold BAMs of samples no longer in the
    # sample sheet (batch05 reported 473 instead of 284, 2026-11-30)
    ids = sheet_ids(run_dir)
    if ids is not None:
        bams = [b for b in bams if b.stem in ids]
    outd = run_dir / "results" / "ontarget_depth"
    min_depth = int(s.get("min_ontarget_depth", 10))
    if not bams:
        say("no BAMs yet - skipping depth step")
        return summarize(s, run_dir, outd, min_depth), False
    outd.mkdir(parents=True, exist_ok=True)
    failed = False
    todo = [b for b in bams if not (outd / f"{b.stem}.mosdepth.summary.txt").exists()]
    min_depth = int(s.get("min_ontarget_depth", 10))
    mosdepth = find_mosdepth(run_dir) if todo else None
    if todo and not mosdepth:
        say("WARNING: mosdepth not found - skipping on-target depth")
        todo = []
    if todo:
        lst = outd / "bams_to_run.txt"
        lst.write_text("\n".join(str(b) for b in todo) + "\n")
        conc = min(int(s.get("max_jobs", 100)), 50)
        cmd = ["sbatch", "--wait", "--parsable",
               "-A", s["slurm_account"], "-p", s["slurm_partition"],
               f"--array=1-{len(todo)}%{conc}",
               "-o", str(run_dir / "logs" / "slurm" / "ontarget_%A_%a.out"),
               str(PIPE / "scripts" / "ontarget_depth_array.sh"),
               str(lst), str(outd), str(TARGETS_BED), mosdepth,
               str(int(s.get("depth_min_mapq", 20))), str(min_depth)]
        say(f"on-target depth for {len(todo)} BAMs (waits until done)")
        if subprocess.call(cmd) != 0:
            say("WARNING: some depth jobs failed - see logs/slurm/ontarget_*.out")
            failed = True
    missing = [b.stem for b in bams if not (outd / f"{b.stem}.mosdepth.summary.txt").exists()]
    return summarize(s, run_dir, outd, min_depth), missing


def read_depth(outd):
    rows = {}
    for f in sorted(outd.glob("*.mosdepth.summary.txt")):
        sid = f.name[: -len(".mosdepth.summary.txt")]
        mean = None
        for line in open(f):
            p = line.rstrip("\n").split("\t")
            if p[0] == "total_region":
                mean = float(p[3])
        pct = None
        thr = outd / f"{sid}.thresholds.bed.gz"
        if thr.exists():
            tot = cov = 0
            with gzip.open(thr, "rt") as g:
                for line in g:
                    if line.startswith("#"):
                        continue
                    p = line.rstrip("\n").split("\t")
                    tot += int(p[2]) - int(p[1])
                    cov += int(p[4])
            pct = 100.0 * cov / tot if tot else 0.0
        rows[sid] = (mean, pct)
    return rows


def summarize(s, run_dir, outd, min_depth):
    """One table per run: sample, HBS, snpArcher QC, on-target depth, metadata."""
    qcdir = run_dir / "results" / "qc_metrics"
    qcdir.mkdir(parents=True, exist_ok=True)
    depth = read_depth(outd) if outd.is_dir() else {}

    qc_cols, qc = [], {}
    qcf = qcdir / "qc_report.tsv"
    if qcf.exists():
        with open(qcf) as f:
            r = csv.reader(f, delimiter="\t")
            hdr = next(r)
            qc_cols = hdr[1:]
            for row in r:
                if row:
                    qc[row[0]] = row[1:]

    ids = sheet_ids(run_dir)
    # With a sample sheet, report exactly its samples (leftover depth files from
    # samples dropped from the run are ignored)
    samples = ids if ids is not None else set(depth) | set(qc)
    if not samples:
        say("nothing to summarize yet")
        return None

    meta_cols, meta = load_metadata(s)
    hcol = s.get("metadata_hbs_column", "HBS")
    meta_cols = [c for c in (meta_cols or []) if c != hcol]

    dcol = f"pct_target_bases_ge_{min_depth}x"
    header = (["sample_id", "hbs_number"] + qc_cols +
              ["ontarget_mean_depth", dcol, "passes_min_depth"] + meta_cols)
    low, no_meta, means = [], [], []
    out = qcdir / "sample_summary.tsv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for sid in sorted(samples, key=lambda x: (hbs_of(x), x)):
            hbs = hbs_of(sid)
            mean, pct = depth.get(sid, (None, None))
            if mean is not None:
                means.append(mean)
            ok = "NA" if mean is None else ("yes" if mean >= min_depth else "no")
            if ok == "no":
                low.append(sid)
            m = meta.get(hbs)
            if meta and m is None:
                no_meta.append(sid)
            w.writerow([sid, hbs] + qc.get(sid, ["NA"] * len(qc_cols)) +
                       ["NA" if mean is None else f"{mean:.2f}",
                        "NA" if pct is None else f"{pct:.1f}", ok] +
                       [(m or {}).get(c, "NA") for c in meta_cols])

    (qcdir / "low_depth_samples.txt").write_text("\n".join(low) + ("\n" if low else ""))
    say(f"sample summary: {out}")
    if means:
        say(f"depth: {len(means)} samples, mean on-target {sum(means)/len(means):.1f}x, "
            f"{len(low)} below {min_depth}x -> results/qc_metrics/low_depth_samples.txt")
    if meta:
        say(f"metadata linked by HBS for {len(samples) - len(no_meta)}/{len(samples)} samples")
        if no_meta:
            say(f"WARNING: no metadata row for: {', '.join(no_meta[:20])}"
                + (" ..." if len(no_meta) > 20 else ""))
    return {"summary": out, "n": len(means), "low": low, "no_meta": no_meta,
            "mean": (sum(means) / len(means)) if means else None, "min_depth": min_depth}


def email_depth(s, run_dir, info, missing):
    if not info:
        send_email(s, "Step 5/5 Depth summary: nothing to summarize", f"Run folder: {run_dir}")
        return
    low, md = info["low"], info["min_depth"]
    bad = bool(low or missing)
    subject = ("Step 5/5 Depth summary: done - pipeline finished"
               + (f", {len(low)} sample(s) below {md}x" if low else "")
               + (f", {len(missing)} depth job(s) FAILED" if missing else ""))
    body = [f"Run folder: {run_dir}",
            f"Samples with depth: {info['n']}",
            "Mean on-target depth: " + (f"{info['mean']:.1f}x" if info["mean"] is not None else "NA"),
            f"Below {md}x: {len(low)}", ""]
    if low:
        body += [f"  {x}" for x in low] + [""]
    if missing:
        body += ["Depth jobs FAILED for:"] + [f"  {x}" for x in missing] + [""]
    if info["no_meta"]:
        body += [f"No metadata row for: {', '.join(info['no_meta'])}", ""]
    body.append(f"Summary table: {info['summary']}")
    send_email(s, subject, "\n".join(body))


# --------------------------------------------------------------- VCF QC
def find_bcftools(s, run_dir):
    if s.get("bcftools_bin") and Path(s["bcftools_bin"]).exists():
        return str(s["bcftools_bin"])
    for base in [CONDA_PREFIX, run_dir / ".snakemake" / "conda"]:
        hits = sorted(base.glob("*/bin/bcftools"))
        if hits:
            return str(hits[0])
    return shutil.which("bcftools")


def run_vcf_qc(s, run_dir):
    """bcftools stats + per-site table for the final VCF -> results/qc/qc_summary/."""
    if s.get("vcf_qc") is False:
        return None
    vdir = run_dir / "results" / "vcfs"
    vcf = next((p for p in [vdir / "filtered.vcf.gz", vdir / "raw.vcf.gz"] if p.exists()), None)
    if vcf is None:
        say("no VCF yet - skipping VCF QC")
        return None
    bcftools = find_bcftools(s, run_dir)
    if not bcftools:
        say("WARNING: bcftools not found - skipping VCF QC (set bcftools_bin in the settings)")
        return None
    outd = run_dir / "results" / "qc" / "qc_summary"
    groups = str(s.get("vcf_check_groups_file") or "")
    if groups and not Path(groups).exists():
        say(f"WARNING: vcf_check_groups_file not found ({groups}) - VCF check runs without groups")
        groups = ""
    bed = run_dir / "config" / "targets_sorted.bed"
    ids = run_dir / "config" / "sample_ids.txt"
    cmd = ["sbatch", "--wait", "--parsable", "-J", f"vcfqc_{run_dir.name}",
           "-A", s["slurm_account"], "-p", s["slurm_partition"],
           "-o", str(run_dir / "logs" / "slurm" / "vcf_qc_%j.out"),
           str(PIPE / "scripts" / "vcf_qc.sh"), str(vcf), str(outd), bcftools,
           str(bed) if bed.exists() else "", str(ids) if ids.exists() else "", groups,
           str(s.get("vcf_check_min_depth", 6)), str(s.get("vcf_check_max_missing", 0.5)),
           run_dir.name]
    say(f"VCF QC + checks on {vcf.name} (waits until done)")
    if subprocess.call(cmd) != 0:
        say("WARNING: VCF QC job failed - see logs/slurm/vcf_qc_*.out")
        return None

    # short plain-text summary next to the tables
    sn = {}
    for line in open(outd / "summary_numbers.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            sn[p[0].rstrip(":")] = p[1]
    tstv = open(outd / "tstv.tsv").readline().split("\t")
    counts = [line.split(None, 1) for line in open(outd / "filter_counts.txt") if line.strip()]
    total = sum(int(c) for c, _ in counts)
    npass = sum(int(c) for c, f in counts if f.strip() == "PASS")
    lines = [f"VCF: {vcf}",
             f"Samples: {sn.get('number of samples', 'NA')}",
             f"Sites: {total}",
             f"SNPs: {sn.get('number of SNPs', 'NA')}",
             f"Indels: {sn.get('number of indels', 'NA')}",
             f"Passing filters: {npass} ({100 * npass / total:.1f}%)" if total else "Passing filters: NA",
             f"Ts/Tv: {tstv[2] if len(tstv) > 2 else 'NA'}",
             "", "Sites per FILTER value:"] + [f"  {c:>10}  {f.strip()}" for c, f in counts]
    chk = outd / "vcf_check" / "vcf_check.txt"
    checks = [l for l in chk.read_text().splitlines() if l.startswith(("OK", "WARN"))] if chk.exists() else []
    lines += ["", "Checks (details: vcf_check/vcf_check.txt):"] + [f"  {l}" for l in checks]
    (outd / "vcf_qc_summary.txt").write_text("\n".join(lines) + "\n")
    for l in lines[1:7] + checks:
        say(f"VCF QC: {l}")
    say(f"VCF QC tables: {outd}")
    return outd


# ------------------------------------------------------ PCA with all PCs
def run_pca_all(s, run_dir):
    """plink2 PCA with one PC per sample -> results/qc/qc_summary/pca_all/.
    snpArcher's QC step keeps only the top 10 PCs (for its dashboard); this reruns
    plink2 on the same input (results/qc/plink_input.vcf.gz) with the same filters."""
    if s.get("pca_all_pcs") is False:
        return None
    vcf = run_dir / "results" / "qc" / "plink_input.vcf.gz"
    fam = run_dir / "results" / "qc" / "plink.fam"
    if not (vcf.exists() and fam.exists()):
        say("no snpArcher QC PLINK files (results/qc/plink_input.vcf.gz, plink.fam) - skipping all-PC PCA")
        return None
    plink2 = None
    for base in [CONDA_PREFIX, run_dir / ".snakemake" / "conda"]:
        hits = sorted(base.glob("*/bin/plink2"))
        if hits:
            plink2 = str(hits[0])
            break
    plink2 = plink2 or shutil.which("plink2")
    if not plink2:
        say("WARNING: plink2 not found - skipping all-PC PCA")
        return None
    # Samples left after snpArcher's --mind filter = lines in its plink.fam
    n = sum(1 for line in open(fam) if line.strip())
    # --mind value snpArcher used: modules.qc.max_sample_missingness, default 0.49
    mind = 0.49
    cfg_file = run_dir / "config" / "config.yaml"
    if cfg_file.exists():
        cfg = yaml.safe_load(cfg_file.read_text()) or {}
        mind = ((cfg.get("modules") or {}).get("qc") or {}).get("max_sample_missingness", mind)
    outd = run_dir / "results" / "qc" / "qc_summary" / "pca_all"
    cmd = ["sbatch", "--wait", "--parsable", "-J", f"pcaall_{run_dir.name}",
           "-A", s["slurm_account"], "-p", s["slurm_partition"],
           "-o", str(run_dir / "logs" / "slurm" / "pca_all_%j.out"),
           str(PIPE / "scripts" / "pca_all.sh"), plink2, str(vcf), str(n), str(mind), str(outd)]
    say(f"PCA with all {n} PCs (waits until done)")
    if subprocess.call(cmd) != 0:
        say("WARNING: all-PC PCA job failed - see logs/slurm/pca_all_*.out")
        return None
    summ = outd / "pca_all_summary.txt"
    for l in (summ.read_text().splitlines() if summ.exists() else []):
        if l.startswith(("OK", "WARN", "eigenvalues")):
            say(f"PCA: {l}")
    say(f"PCA (all PCs): {outd}")
    return outd


# ------------------------------------------------- VCF backups / overwrite check
def final_vcfs(folder):
    """Final VCFs (raw/filtered) in a run's results/vcfs/, plus their index files."""
    vdir = Path(folder) / "results" / "vcfs"
    vcfs = sorted(vdir.glob("*.vcf.gz"))
    idx = [Path(str(v) + x) for v in vcfs for x in (".tbi", ".csi") if Path(str(v) + x).exists()]
    return vcfs, idx


def keep_dir(s, run_dir):
    keep_root = str(s.get("keep_results_root") or "").strip()
    return Path(keep_root) / run_dir.name if keep_root else None


def backup_root(s, run_dir):
    """Backups go with the kept results (/projects), since scratch is purged."""
    return (keep_dir(s, run_dir) or run_dir) / "vcf_backups"


def _manifest(files):
    return "".join(f"{f.name}\t{f.stat().st_size}\t{int(f.stat().st_mtime)}\n" for f in files)


def backup_vcfs(s, run_dir):
    """Copy the run's current final VCFs (+ indexes and sample list) to
    vcf_backups/<date_time>/ before anything runs. Skipped if the newest backup
    already holds these exact files. Returns the backup folder or None."""
    vcfs, idx = final_vcfs(run_dir)
    if not vcfs:
        return None
    files = vcfs + idx
    man = _manifest(files)
    root = backup_root(s, run_dir)
    old = sorted(p for p in root.glob("*/manifest.tsv")) if root.is_dir() else []
    if old and old[-1].read_text() == man:
        say(f"VCF backup: current VCF already backed up in {old[-1].parent}")
        return old[-1].parent
    dest = root / time.strftime("%Y-%m-%d_%H%M%S")
    dest.mkdir(parents=True)
    say(f"VCF backup: copying {', '.join(v.name for v in vcfs)} to {dest}")
    try:
        for f in files:
            shutil.copy2(f, dest / f.name)
        for f in ["config/samples.csv", "config/sample_ids.txt", "results/genomics_db/mapfile.txt"]:
            if (run_dir / f).exists():
                shutil.copy2(run_dir / f, dest / Path(f).name)
    except OSError as e:
        shutil.rmtree(dest, ignore_errors=True)
        die(f"VCF backup failed ({e}) - nothing was run. Free up space, or delete old "
            f"backups in {root}, then start again.")
    (dest / "manifest.tsv").write_text(man)   # written last: marks a complete backup
    return dest


def vcf_sample_ids(run_dir):
    """Samples the existing VCF was made from (GenomicsDB sample map), else the last sample list."""
    for f, col in [(run_dir / "results" / "genomics_db" / "mapfile.txt", "\t"),
                   (run_dir / "config" / "sample_ids.txt", None)]:
        if f.exists():
            return {l.split(col)[0].strip() for l in f.read_text().splitlines() if l.strip()}
    return None


def check_overwrite(s, run_dir):
    """If this run folder already has a finished VCF, say what this run will do to it
    and ask for 'yes'. Returns True to go ahead."""
    vcfs, _ = final_vcfs(run_dir)
    kd = keep_dir(s, run_dir)
    kept = final_vcfs(kd)[0] if kd else []
    if not vcfs and not kept:
        return True
    rows, _, _ = collect_samples(s, quiet=True)
    new = {r[0] for r in rows}
    old = vcf_sample_ids(run_dir)
    print("\n" + "=" * 72)
    print(f"Run '{run_dir.name}' already has a finished VCF:")
    for v in vcfs:
        print(f"  {v}  ({time.strftime('%Y-%m-%d %H:%M', time.localtime(v.stat().st_mtime))})")
    for v in kept:
        print(f"  kept copy: {v}")
    if old is None:
        print(f"Samples: can't tell which samples the old VCF has; this run uses {len(new)}.")
    elif old == new:
        print(f"Samples: same {len(new)} samples as the old VCF. Only steps whose inputs")
        print("changed are redone, so the VCF is most likely kept as it is.")
    else:
        add, rem = sorted(new - old), sorted(old - new)
        print(f"Samples: CHANGED - old VCF {len(old)}, this run {len(new)} "
              f"(+{len(add)} added, -{len(rem)} removed).")
        for label, ids in [("added", add), ("removed", rem)]:
            if ids:
                print(f"  {label}: {', '.join(ids[:10])}" + (" ..." if len(ids) > 10 else ""))
        print("The VCF WILL BE REPLACED. To keep it, use a new run_name instead.")
    if vcfs:
        print(f"The current VCF is backed up first, to {backup_root(s, run_dir)}/<date_time>/")
    print("=" * 72)
    if not sys.stdin.isatty():
        print("Not started: no terminal to answer in. Rerun with --overwrite to go ahead.")
        return False
    try:
        ans = input("Type yes to start the run, anything else to stop: ").strip().lower()
    except EOFError:
        ans = ""
    if ans != "yes":
        print("Stopped - nothing was run or changed.")
        return False
    return True


# ------------------------------------------------------- copy results back
# Big working files (BAMs, GenomicsDB workspace, reference copy) stay in output_root
# (meant to be /scratch); everything you keep goes to keep_results_root (meant to be /projects).
# The kept copy (keep_results_root/<run_name>/) is laid out more simply than the working
# folder, which keeps snpArcher's own layout (it needs it). Working path -> kept path:
RELOCATE = [
    ("benchmarks", "pipeline_config/benchmarks"),
    ("config", "pipeline_config/config"),
    ("profile", "pipeline_config/profile"),
    ("edit_me_used_for_this_run.yaml", "pipeline_config/edit_me_used_for_this_run.yaml"),
    ("pipeline_console.log", "logs/pipeline_console.log"),          # runs started before it moved to logs/
    ("results/qc_metrics", "results/qc/qc_metrics"),
    ("results/ontarget_depth", "results/qc/ontarget_depth"),
    ("results/fastp", "results/pipeline_outputs/fastp"),
    ("results/genomics_db", "results/pipeline_outputs/genomics_db"),
    ("results/gvcfs", "results/pipeline_outputs/gvcfs"),
    ("results/intervals", "results/pipeline_outputs/intervals"),
]
COPY_EXCLUDE = ["COPIED_TO.txt", "COPIED_FROM.txt", "results/bams/", "results/filtered_fastqs/",
                "results/reference/", "results/gatk_genomics_db/", "results/fastqs/", ".snakemake/",
                "vcf_backups/"]


def _copy_item(src, dst):
    """Copy one file or folder (merging into an existing folder). Returns 0 on success."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if shutil.which("rsync"):
        return subprocess.call(["rsync", "-a", f"{src}/" if src.is_dir() else str(src),
                                f"{dst}/" if src.is_dir() else str(dst)])
    try:
        if src.is_dir():
            shutil.copytree(src, dst, symlinks=True, dirs_exist_ok=True)
        else:
            shutil.copy2(src, dst)
        return 0
    except (OSError, shutil.Error) as e:
        say(f"copy error: {e}")
        return 1


def copy_results(s, run_dir):
    keep_root = str(s.get("keep_results_root") or "").strip()
    if not keep_root:
        return True
    dest = Path(keep_root) / run_dir.name
    if dest.resolve() == run_dir.resolve():
        return True
    if not list((run_dir / "results" / "vcfs").glob("*.vcf.gz")):
        say(f"no VCF yet - results NOT copied to {dest} (run with --copy-results once it finishes)")
        return False
    dest.mkdir(parents=True, exist_ok=True)
    # a kept copy made with an older layout: move its items to the new places first
    for old, new in RELOCATE + [("COPIED_FROM.txt", "pipeline_config/COPIED_FROM.txt")]:
        if (dest / old).exists() and not (dest / new).exists():
            (dest / new).parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(dest / old), str(dest / new))

    # Never overwrite a kept VCF: if the kept one differs from the one about to be
    # copied (size/date), move it to vcf_backups/<date_time>_kept_copy/ first.
    src_vcfs, src_idx = final_vcfs(run_dir)
    src = {f.name: f for f in src_vcfs + src_idx}
    kv, ki = final_vcfs(dest)
    changed = [f for f in kv + ki if f.name not in src or _manifest([f]) != _manifest([src[f.name]])]
    if changed:
        bdir = dest / "vcf_backups" / (time.strftime("%Y-%m-%d_%H%M%S") + "_kept_copy")
        bdir.mkdir(parents=True, exist_ok=True)
        for f in changed:
            shutil.move(str(f), str(bdir / f.name))
        (bdir / "manifest.tsv").write_text(_manifest(sorted(bdir.glob("*.vcf.gz*"))))
        say(f"kept VCF differed from the new one - moved to {bdir}")

    say(f"copying results (VCFs, GVCFs, QC, logs; not BAMs) to {dest}")
    excl = COPY_EXCLUDE + [w for w, _ in RELOCATE]
    if shutil.which("rsync"):
        cmd = (["rsync", "-a"] + [f"--exclude=/{e.rstrip('/')}" for e in excl]
               + [f"{run_dir}/", f"{dest}/"])
        rc = subprocess.call(cmd)
    else:  # no rsync: plain Python copy with the same exclusions
        skip = {(run_dir / e.rstrip("/")).resolve() for e in excl}
        try:
            shutil.copytree(run_dir, dest, symlinks=True, dirs_exist_ok=True,
                            ignore=lambda d, names: [n for n in names
                                                     if (Path(d) / n).resolve() in skip])
            rc = 0
        except (OSError, shutil.Error) as e:
            say(f"copy error: {e}")
            rc = 1
    # results/qc is remade every run: files in the kept copy that this run doesn't have
    # (e.g. a stale plink.mindrem.id from an earlier run, or files added by hand) are
    # moved to old_qc_files/<date_time>/ so they aren't mixed in with this run's QC.
    # qc_metrics and ontarget_depth are copied in below from their working-folder places.
    src_qc, dst_qc = run_dir / "results" / "qc", dest / "results" / "qc"
    if rc == 0 and src_qc.is_dir() and dst_qc.is_dir():
        old = dest / "old_qc_files" / time.strftime("%Y-%m-%d_%H%M%S")
        moved = 0
        for f in sorted(dst_qc.rglob("*"), reverse=True):   # files before their folders
            rel = f.relative_to(dst_qc)
            if rel.parts[0] in ("qc_metrics", "ontarget_depth") or (src_qc / rel).exists():
                continue
            if f.is_dir() and not f.is_symlink():
                if not any(f.iterdir()):
                    f.rmdir()
            else:
                (old / rel).parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(f), str(old / rel))
                moved += 1
        if moved:
            say(f"{moved} old file(s) in the kept results/qc are not from this run - moved to {old}")
    for w, k in RELOCATE:
        if rc == 0 and (run_dir / w).exists():
            rc = _copy_item(run_dir / w, dest / k)
    if rc != 0:
        say(f"WARNING: copying results failed (code {rc}) - nothing in {run_dir} was deleted; "
            "fix the problem (disk space?) and run: bash run_pipeline.sh --copy-results")
        return False
    stamp = time.strftime("%Y-%m-%d %H:%M")
    (run_dir / "COPIED_TO.txt").write_text(f"{dest}\ncopied {stamp}\n")
    (dest / "pipeline_config").mkdir(exist_ok=True)
    (dest / "pipeline_config" / "COPIED_FROM.txt").write_text(
        f"{run_dir}\ncopied {stamp}\nBAMs and other large working files stayed there "
        "(scratch is cleaned automatically; see README).\n")
    say(f"results copied to {dest}")
    return True


# ------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="CTS VCF pipeline")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--dry-run", action="store_true", help="show the plan, run nothing")
    g.add_argument("--prepare-only", action="store_true", help="build the run folder only")
    g.add_argument("--depth-only", action="store_true", help="only run the depth summary")
    g.add_argument("--unlock", action="store_true", help="clear a stale Snakemake lock")
    g.add_argument("--test-email", action="store_true", help="send a test email and stop")
    g.add_argument("--copy-results", action="store_true",
                   help="only copy finished results to keep_results_root")
    g.add_argument("--vcf-qc-only", action="store_true",
                   help="only (re)run the VCF quality stats on the finished VCF")
    g.add_argument("--pca-only", action="store_true",
                   help="only (re)run the PCA with all PCs on a finished run")
    g.add_argument("--check-overwrite", action="store_true",
                   help="only ask for confirmation if the run already has a VCF (used by run_pipeline.sh)")
    ap.add_argument("--overwrite", action="store_true",
                    help="don't ask before rerunning a run that already has a VCF (it is still backed up)")
    ap.add_argument("--forcerun", nargs="+", metavar="RULE", default=[],
                    help="redo these snpArcher steps (and everything after them), e.g. after "
                         "changing a setting: --forcerun gatk_genotype_gvcfs")
    args = ap.parse_args()

    s = load_settings()
    run_dir = Path(s["output_root"]) / str(s["run_name"])
    if args.check_overwrite:   # read-only: makes no folders or files
        return 0 if (args.overwrite or check_overwrite(s, run_dir)) else 1
    (run_dir / "logs" / "slurm").mkdir(parents=True, exist_ok=True)
    say(f"run folder: {run_dir}")

    if args.test_email:
        if not s.get("notify_email"):
            die("notify_email is empty in the settings file")
        send_email(s, "Test email", f"Email notifications work for run folder {run_dir}.")
        return 0
    if args.depth_only:
        email_depth(s, run_dir, *run_depth(s, run_dir))
        return 0
    if args.copy_results:
        return 0 if copy_results(s, run_dir) else 1
    if args.vcf_qc_only:
        ok = run_vcf_qc(s, run_dir) is not None
        if ok and (run_dir / "COPIED_TO.txt").exists():
            copy_results(s, run_dir)   # refresh the /projects copy with the new QC files
        return 0 if ok else 1
    if args.pca_only:
        ok = run_pca_all(s, run_dir) is not None
        if ok and (run_dir / "COPIED_TO.txt").exists():
            copy_results(s, run_dir)   # refresh the /projects copy with the PCA files
        return 0 if ok else 1

    full_run = not (args.prepare_only or args.unlock or args.dry_run)
    if full_run and not (args.overwrite or os.environ.get("CTS_OVERWRITE_OK")):
        # run_pipeline.sh asks before submitting; this covers starting it another way
        if not check_overwrite(s, run_dir):
            return 1
    if full_run:
        backup_vcfs(s, run_dir)   # before the sample sheet/configs are touched

    shutil.copy(SETTINGS, run_dir / "edit_me_used_for_this_run.yaml")
    samples_csv = run_dir / "config" / "samples.csv"
    sample_ids = build_sample_sheet(s, samples_csv)
    _, meta = load_metadata(s)
    metadata_csv = write_snparcher_metadata(s, run_dir, sample_ids, meta)
    prepare_targets(s, run_dir)
    render_config(s, run_dir, samples_csv, metadata_csv, len(sample_ids))
    profile_dir = render_profile(s, run_dir)
    stage_reference(s, run_dir)

    if args.prepare_only:
        say("prepared - nothing run")
        return 0
    if args.unlock:
        return run_snakemake(run_dir, profile_dir, ["--unlock"])
    force = ["--forcerun"] + args.forcerun if args.forcerun else []
    if args.dry_run:
        return run_snakemake(run_dir, profile_dir, ["-n", "--quiet", "rules"] + force)

    if not os.environ.get("STY") and not os.environ.get("TMUX"):
        say("WARNING: not inside screen - closing this terminal will stop the run")

    # Pre-pass: build snpArcher's interval lists (its "checkpoint" steps) on their own
    # first. Then the main run knows every job from the start, which avoids a
    # Snakemake bug with grouped jobs (crash "KeyError: <rule name>") that happens
    # when the job plan grows in the middle of a run. Takes a few minutes; skipped
    # automatically when the interval lists already exist.
    say("pre-pass: building interval lists before the main run")
    rc = run_snakemake(run_dir, profile_dir,
                       ["--until", "create_gvcf_intervals", "create_db_intervals"])
    if rc != 0:
        say(f"WARNING: interval pre-pass exited with code {rc} - continuing with the main run")

    monitor = RunMonitor(s, run_dir, sample_ids)
    rc = run_snakemake(run_dir, profile_dir, force, monitor)
    save_index(s, run_dir)
    monitor.finish(rc)
    email_depth(s, run_dir, *run_depth(s, run_dir))
    run_vcf_qc(s, run_dir)
    run_pca_all(s, run_dir)
    copy_results(s, run_dir)
    vcfs = sorted((run_dir / "results" / "vcfs").glob("*.vcf.gz"))
    say("snpArcher " + ("finished OK" if rc == 0 else f"exited with errors (code {rc}) - check the log above"))
    for v in vcfs:
        say(f"VCF: {v}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
