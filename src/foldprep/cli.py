import sys
import argparse
from pathlib import Path
import logging

from foldprep.tsv2boltz import BoltzConverter


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert TSV to AlphaFold3 JSON format or ColabFold FASTA format or Boltz YAML format"
    )
    parser.add_argument("input_tsv", help="Input TSV file")
    parser.add_argument(
        "-o",
        "--output-dir",
        default=".",
        help="Output directory for YAML/JSON/FASTA files (default: .)",
    )
    parser.add_argument(
        "--workdir", default=".", help="Work directory for relative paths (default: .)"
    )
    parser.add_argument(
        "--mode",
        choices=["alphafold3", "colabfold", "boltz"],
        default="alphafold3",
        help="Output mode: alphafold3 (JSON files) or colabfold (FASTA files) or boltz (FASTA files) (default: alphafold3)",
    )
    parser.add_argument(
        "--pool",
        action="store_true",
        help="Enables pool mode (default: FALSE)",
    )

    args = parser.parse_args()

    if not Path(args.input_tsv).exists():
        logging.error(f"Error: Input file {args.input_tsv} does not exist")
        sys.exit(1)

    if args.mode == "boltz":
        converter = BoltzConverter(
            args.input_tsv, args.workdir, args.output_dir, args.pool
        )
        converter.run()
