"""Assemble and bin the five Illumina shotgun samples with MEGAHIT and MetaBAT2.

Reads are the subsampled FASTQ files already used for the mapping benchmark.
Each file is R1 followed by R2. CheckM2 is attempted separately.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
READS = ROOT / "benchmarks" / "cache" / "reads" / "sub"
WORK = ROOT / "benchmarks" / "cache" / "work"
RUNS = ["SRR14860069", "SRR14860070", "SRR14860071", "SRR14860074", "SRR14860174"]


def split_pairs(fastq: Path, r1: Path, r2: Path) -> None:
    if r1.exists() and r2.exists() and r1.stat().st_size > 0 and r2.stat().st_size > 0:
        return
    with fastq.open() as source, r1.open("w") as left, r2.open("w") as right:
        while True:
            header = source.readline()
            if not header:
                break
            seq = source.readline()
            plus = source.readline()
            qual = source.readline()
            target = left if header.rstrip().endswith("/1") else right
            target.write(header)
            target.write(seq)
            target.write(plus)
            target.write(qual)


def execute(cmd: list[str], **kwargs) -> None:
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, **kwargs)


def assemble(run: str) -> None:
    fastq = READS / f"{run}.fastq"
    r1 = WORK / f"{run}_R1.fastq"
    r2 = WORK / f"{run}_R2.fastq"
    split_pairs(fastq, r1, r2)
    out = WORK / f"megahit_{run}"
    contigs = out / "final.contigs.fa"
    if not contigs.exists():
        if out.exists():
            # MEGAHIT refuses a non-empty output directory from a failed start.
            failed = out / "checkpoints.txt"
            if not contigs.exists() and not failed.exists():
                pass
        execute(
            [
                "megahit",
                "-1",
                str(r1),
                "-2",
                str(r2),
                "-o",
                str(out),
                "-t",
                "4",
                "-m",
                "0.4",
                "--min-contig-len",
                "500",
            ]
        )
    bam = WORK / f"{run}.megahit.bam"
    if not bam.exists():
        align = subprocess.Popen(
            ["minimap2", "-ax", "sr", "-t", "4", str(contigs), str(r1), str(r2)],
            stdout=subprocess.PIPE,
        )
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", "2", "-m", "1G", "-o", str(bam)],
            stdin=align.stdout,
        )
        assert align.stdout is not None
        align.stdout.close()
        sort.wait()
        align.wait()
        if align.returncode != 0 or sort.returncode != 0:
            raise RuntimeError(f"alignment failed for {run}: minimap2 {align.returncode}, samtools {sort.returncode}")
        execute(["samtools", "index", str(bam)])
    depth = WORK / f"{run}.depth.txt"
    if not depth.exists():
        execute(
            [
                "jgi_summarize_bam_contig_depths",
                "--outputDepth",
                str(depth),
                str(bam),
            ]
        )
    bin_dir = WORK / f"bins_{run}"
    bin_dir.mkdir(parents=True, exist_ok=True)
    existing = list(bin_dir.glob("*.fa"))
    if not existing:
        execute(
            [
                "metabat2",
                "-i",
                str(contigs),
                "-a",
                str(depth),
                "-o",
                str(bin_dir / "bin"),
                "-m",
                "1500",
                "-t",
                "4",
                "--seed",
                "42",
            ]
        )
    bins = list(bin_dir.glob("*.fa"))
    print(run, "bins", len(bins), "contigs", contigs.stat().st_size, flush=True)


def main() -> None:
    for run in RUNS:
        assemble(run)


if __name__ == "__main__":
    main()
