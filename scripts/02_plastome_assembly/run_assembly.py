# Download, clean and assemble every run in a download list, one run at a time
# so that raw reads never pile up on disk.
#
# python run_assembly.py --list data/ncbi_metadata/wgs_download_list.csv --type wgs \
#        --ref data/reference/NC_062148.1.fasta --workdir /path/to/scratch

import os
import argparse
import subprocess
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--list", required=True, help="csv with a 'Run' column (from select_runs.py)")
parser.add_argument("--type", required=True, choices=["wgs", "tc"], help="wgs or target capture")
parser.add_argument("--ref", required=True, help="reference plastome fasta")
parser.add_argument("--workdir", required=True)
parser.add_argument("--threads", type=int, default=16)
parser.add_argument("--min_cov", type=int, default=20, help="mask sites below this depth")
args = parser.parse_args()

args.list = os.path.abspath(args.list)
args.workdir = os.path.abspath(args.workdir)

here = os.path.dirname(os.path.abspath(__file__))
download = os.path.join(here, "..", "01_download", "download_srr.sh")
clean = os.path.join(here, "..", "01_download", "clean_reads.sh")
assemble = os.path.join(here, "assemble_plastome.sh")

raw_dir = os.path.join(args.workdir, f"{args.type}_raw_data")
cleaned_dir = os.path.join(args.workdir, f"{args.type}_cleaned_data")
read_dir = os.path.join(cleaned_dir, f"{args.type}_cleaned_rawreads")
out_dir = os.path.join(args.workdir, f"{args.type}_consensus_output")
for d in (raw_dir, cleaned_dir, out_dir):
    os.makedirs(d, exist_ok=True)

ref = os.path.abspath(args.ref)
os.chdir(args.workdir)

for srr in pd.read_csv(args.list)["Run"]:
    prefix = f"{srr}_{args.type}"
    with open(os.path.join(out_dir, f"{srr}_process.log"), "w") as log:
        steps = [
            ["bash", download, srr, raw_dir, str(args.threads)],
            ["bash", clean, raw_dir, str(args.threads), cleaned_dir, args.type],
            ["bash", assemble, ref, read_dir, prefix, out_dir, str(args.threads), str(args.min_cov)],
        ]
        for cmd in steps:
            if subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode != 0:
                print(f"{srr}: failed at {os.path.basename(cmd[1])}, see log")
                break
        else:
            # Remove cleaned reads only after a successful assembly.
            for mate in (1, 2):
                f = os.path.join(read_dir, f"{prefix}_cleaned_{mate}.fastq.gz")
                if os.path.exists(f):
                    os.remove(f)
            continue
        raise SystemExit(f"Assembly stopped at {srr}; reads retained for inspection")
