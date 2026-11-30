#!/usr/bin/env python3
"""Differential parity and portability test suite for kd-kraken2 (KelpieTax)."""

from __future__ import annotations

import argparse
import gzip
import json
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def make_synthetic_prok_genome(path: Path, length: int = 80_000, seed: int = 42) -> str:
    rng = random.Random(seed)
    bases = "ACGT"
    seq = "".join(rng.choice(bases) for _ in range(length))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(">prok_chr1\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")
    return seq


def read_single_fasta(path: Path) -> str:
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            chunks.append(line.upper())
    return "".join(chunks)


def revcomp(seq: str) -> str:
    tr = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(tr)[::-1]


def build_minimal_taxonomy(tax_dir: Path) -> None:
    tax_dir.mkdir(parents=True, exist_ok=True)
    # Minimal valid NCBI-style taxonomy tree: root(1) -> Bacteria(2) -> Pseudomonadota(1224) -> Escherichia(561) -> E. coli(562)
    nodes = [
        "1\t|\t1\t|\tno rank\t|\t",
        "2\t|\t1\t|\tsuperkingdom\t|\t",
        "1224\t|\t2\t|\tphylum\t|\t",
        "561\t|\t1224\t|\tgenus\t|\t",
        "562\t|\t561\t|\tspecies\t|\t",
    ]
    names = [
        "1\t|\troot\t|\t\t|\tscientific name\t|",
        "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
        "1224\t|\tPseudomonadota\t|\t\t|\tscientific name\t|",
        "561\t|\tEscherichia\t|\t\t|\tscientific name\t|",
        "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|",
    ]
    (tax_dir / "nodes.dmp").write_text("\n".join(nodes) + "\n", encoding="utf-8")
    (tax_dir / "names.dmp").write_text("\n".join(names) + "\n", encoding="utf-8")


def write_tagged_library_fasta(src_seq: str, out_fa: Path, taxid: int = 562) -> None:
    with open(out_fa, "w", encoding="utf-8") as fh:
        fh.write(f">prok_chr1|kraken:taxid|{taxid}\n")
        for i in range(0, len(src_seq), 80):
            fh.write(src_seq[i : i + 80] + "\n")


def generate_reads(
    genome_seq: str,
    out_dir: Path,
    n_pos: int = 300,
    n_neg: int = 60,
    read_len: int = 150,
    seed: int = 101,
) -> dict[str, Path]:
    rng = random.Random(seed)
    se_fq = out_dir / "reads_se.fastq"
    se_gz = out_dir / "reads_se.fastq.gz"
    r1_fq = out_dir / "reads_r1.fastq"
    r2_fq = out_dir / "reads_r2.fastq"
    bases = "ACGT"
    qual = "I" * read_len
    n = len(genome_seq)

    def mutate(s: str, rate: float = 0.01) -> str:
        out = list(s)
        for idx in range(len(out)):
            if rng.random() < rate:
                out[idx] = rng.choice([b for b in bases if b != out[idx]])
        return "".join(out)

    se_lines: list[str] = []
    r1_lines: list[str] = []
    r2_lines: list[str] = []

    for i in range(n_pos):
        start = rng.randint(0, n - 450)
        frag = genome_seq[start : start + 400]
        r1 = mutate(frag[:read_len], 0.01)
        r2 = mutate(revcomp(frag[-read_len:]), 0.01)
        se_lines.append(f"@pos_{i}\n{r1}\n+\n{qual}\n")
        r1_lines.append(f"@pair_pos_{i}/1\n{r1}\n+\n{qual}\n")
        r2_lines.append(f"@pair_pos_{i}/2\n{r2}\n+\n{qual}\n")

    for i in range(n_neg):
        decoy1 = "".join(rng.choice(bases) for _ in range(read_len))
        decoy2 = "".join(rng.choice(bases) for _ in range(read_len))
        se_lines.append(f"@neg_{i}\n{decoy1}\n+\n{qual}\n")
        r1_lines.append(f"@pair_neg_{i}/1\n{decoy1}\n+\n{qual}\n")
        r2_lines.append(f"@pair_neg_{i}/2\n{decoy2}\n+\n{qual}\n")

    se_text = "".join(se_lines)
    se_fq.write_text(se_text, encoding="utf-8")
    with gzip.open(se_gz, "wt", encoding="utf-8") as gz:
        gz.write(se_text)
    r1_fq.write_text("".join(r1_lines), encoding="utf-8")
    r2_fq.write_text("".join(r2_lines), encoding="utf-8")
    return {"se_fq": se_fq, "se_gz": se_gz, "r1_fq": r1_fq, "r2_fq": r2_fq}


def run_cmd(cmd: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def build_db(tool_build_cmd: list[str], db_dir: Path, lib_fa: Path, threads: int) -> None:
    if db_dir.exists():
        shutil.rmtree(db_dir)
    build_minimal_taxonomy(db_dir / "taxonomy")
    run_cmd([*tool_build_cmd, "--add-to-library", str(lib_fa), "--db", str(db_dir), "--no-masking"])
    run_cmd([*tool_build_cmd, "--build", "--db", str(db_dir), "--threads", str(threads)])


def classify_and_read(
    cmd_prefix: list[str],
    db_dir: Path,
    extra_args: list[str],
    inputs: list[Path],
    out_dir: Path,
    tag: str,
) -> tuple[str, str, str]:
    out_file = out_dir / f"{tag}.out"
    rep_file = out_dir / f"{tag}.report"
    proc = run_cmd(
        [
            *cmd_prefix,
            "--db",
            str(db_dir),
            "--output",
            str(out_file),
            "--report",
            str(rep_file),
            *extra_args,
            *[str(p) for p in inputs],
        ]
    )
    return (
        out_file.read_text(encoding="utf-8"),
        rep_file.read_text(encoding="utf-8"),
        proc.stderr,
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Parity and portability test for kd-kraken2.")
    parser.add_argument("--dist-dir", type=Path, required=True, help="Installed kd-kraken2 dist directory")
    parser.add_argument("--stock-dir", type=Path, default=None, help="Optional unmodified stock Kraken2 dist dir")
    parser.add_argument("--genome", type=Path, default=None, help="Optional prokaryotic FASTA (e.g. prok_genome_500kb.fa)")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    kd_bin = args.dist_dir / "kd-kraken2"
    if not kd_bin.exists():
        raise FileNotFoundError(f"Missing kd-kraken2 executable: {kd_bin}")

    # 1. Verify --doctor and --version
    doc_proc = run_cmd([str(kd_bin), "--doctor-json"])
    doc = json.loads(doc_proc.stdout)
    assert doc["all_binaries_ok"] is True, f"--doctor reported missing binaries: {doc}"
    ver_proc = run_cmd([str(kd_bin), "--version"])
    assert "kd-kraken2" in ver_proc.stdout

    with tempfile.TemporaryDirectory(prefix="kd_kraken2_parity_") as tmp:
        work = Path(tmp)
        if args.genome and args.genome.exists():
            genome_seq = read_single_fasta(args.genome)
            genome_label = args.genome.name
        else:
            synth_fa = work / "synth_prok.fa"
            genome_seq = make_synthetic_prok_genome(synth_fa)
            genome_label = "synthetic_80kb"

        lib_fa = work / "tagged_prok.fa"
        write_tagged_library_fasta(genome_seq, lib_fa, taxid=562)
        reads = generate_reads(genome_seq, work, n_pos=300, n_neg=60)

        kd_db = work / "db_kd"
        build_db([str(kd_bin), "build"], kd_db, lib_fa, args.threads)
        for fname in ("hash.k2d", "taxo.k2d", "opts.k2d"):
            assert (kd_db / fname).is_file(), f"Missing built DB file {fname}"

        # Inspect works cleanly
        insp = run_cmd([str(kd_bin), "inspect", "--db", str(kd_db)])
        assert "Escherichia coli" in insp.stdout

        # Test modes on kd-kraken2
        out_kd_se, rep_kd_se, _ = classify_and_read(
            [str(kd_bin)], kd_db, ["--threads", str(args.threads), "--use-names"], [reads["se_fq"]], work, "kd_se"
        )
        out_kd_gz, rep_kd_gz, _ = classify_and_read(
            [str(kd_bin)], kd_db, ["--threads", str(args.threads), "--gzip-compressed", "--use-names"], [reads["se_gz"]], work, "kd_gz"
        )
        assert out_kd_se == out_kd_gz and rep_kd_se == rep_kd_gz, "Gzipped input differed from plain FASTQ"

        out_kd_pe, rep_kd_pe, _ = classify_and_read(
            [str(kd_bin)], kd_db, ["--threads", str(args.threads), "--paired", "--use-names"], [reads["r1_fq"], reads["r2_fq"]], work, "kd_pe"
        )
        out_kd_mmap, rep_kd_mmap, _ = classify_and_read(
            [str(kd_bin)], kd_db, ["--threads", str(args.threads), "--memory-mapping", "--use-names"], [reads["se_fq"]], work, "kd_mmap"
        )
        assert out_kd_se == out_kd_mmap and rep_kd_se == rep_kd_mmap, "--memory-mapping differed from in-RAM mode"

        # Generous --memory-budget stays in-RAM load; tiny --memory-budget (64M) triggers auto --memory-mapping
        out_kd_bhigh, rep_kd_bhigh, err_bhigh = classify_and_read(
            [str(kd_bin), "--memory-budget", "4G"], kd_db, ["--use-names"], [reads["se_fq"]], work, "kd_bhigh"
        )
        assert "mode=in-RAM load" in err_bhigh, f"Expected in-RAM mode for 4G budget, got: {err_bhigh}"
        assert out_kd_bhigh == out_kd_se and rep_kd_bhigh == rep_kd_se

        out_kd_blow, rep_kd_blow, err_blow = classify_and_read(
            [str(kd_bin), "--memory-budget", "64M"], kd_db, ["--use-names"], [reads["se_fq"]], work, "kd_blow"
        )
        assert "mode=memory-mapping (auto)" in err_blow, f"Expected auto memory-mapping for 64M budget, got: {err_blow}"
        assert out_kd_blow == out_kd_se and rep_kd_blow == rep_kd_se

        # Verify expected biological accuracy on synthetic reads (300 pos, 60 neg)
        pos_classified = sum(
            1 for line in out_kd_se.splitlines() if line.startswith("C\tpos_") and "taxid 562" in line
        )
        neg_unclassified = sum(
            1 for line in out_kd_se.splitlines() if line.startswith("U\tneg_")
        )
        assert pos_classified >= 295, f"Expected >=295/300 positive reads classified to taxid 562, got {pos_classified}"
        assert neg_unclassified == 60, f"Expected 60/60 negative reads unclassified, got {neg_unclassified}"

        stock_checked = False
        stock_diffs = 0
        if args.stock_dir is not None:
            stock_checked = True
            stock_db = work / "db_stock"
            build_db([str(args.stock_dir / "kraken2-build")], stock_db, lib_fa, args.threads)

            # Classify with stock kraken2 on stock_db AND cross-check kd-kraken2 on stock_db and kd_db
            out_st_se, rep_st_se, _ = classify_and_read(
                [str(args.stock_dir / "kraken2")], stock_db, ["--threads", str(args.threads), "--use-names"], [reads["se_fq"]], work, "st_se"
            )
            out_st_pe, rep_st_pe, _ = classify_and_read(
                [str(args.stock_dir / "kraken2")], stock_db, ["--threads", str(args.threads), "--paired", "--use-names"], [reads["r1_fq"], reads["r2_fq"]], work, "st_pe"
            )
            out_st_mmap, rep_st_mmap, _ = classify_and_read(
                [str(args.stock_dir / "kraken2")], stock_db, ["--threads", str(args.threads), "--memory-mapping", "--use-names"], [reads["se_fq"]], work, "st_mmap"
            )

            comparisons = [
                ("se_out", out_kd_se, out_st_se),
                ("se_report", rep_kd_se, rep_st_se),
                ("pe_out", out_kd_pe, out_st_pe),
                ("pe_report", rep_kd_pe, rep_st_pe),
                ("mmap_out", out_kd_mmap, out_st_mmap),
                ("mmap_report", rep_kd_mmap, rep_st_mmap),
                ("budget_low_out", out_kd_blow, out_st_se),
                ("budget_low_report", rep_kd_blow, rep_st_se),
            ]
            for label, a, b in comparisons:
                if a != b:
                    stock_diffs += 1
                    print(f"DIFF in {label}!", file=sys.stderr)
            assert stock_diffs == 0, f"Found {stock_diffs} diffs vs stock kraken2"

        summary = {
            "status": "PASS",
            "genome_fixture": genome_label,
            "genome_bp": len(genome_seq),
            "db_bytes": sum((kd_db / f).stat().st_size for f in ("hash.k2d", "taxo.k2d", "opts.k2d")),
            "pos_classified": pos_classified,
            "pos_total": 300,
            "neg_unclassified": neg_unclassified,
            "neg_total": 60,
            "memory_budget_high_mode": "in-RAM load",
            "memory_budget_low_mode": "memory-mapping (auto)",
            "stock_compared": stock_checked,
            "stock_diffs": stock_diffs,
            "doctor": doc,
        }
        print(json.dumps(summary, indent=2))
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
