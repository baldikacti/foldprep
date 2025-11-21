import os
import yaml
from pathlib import Path

from foldprep.utils import (
    read_tsv,
    process_fasta,
    get_entry_type,
    is_dna_sequence,
    is_rna_sequence,
)
from foldprep.uniprotfetcher import UniprotFetcher


class BoltzConverter:
    def __init__(self, tsv_file: str, workdir: str = ".") -> None:
        self.workdir = Path(workdir)
        self.tsv_dict = read_tsv(tsv_file)
        self.base_structure = {"version": 1, "sequences": []}

    def create_boltz_yaml(self, bait_entry, target_entry, output_filename):
        """
        Create a Boltz YAML file for a bait-target combination.

        Args:
            bait_entry: Dictionary containing bait information
            target_entry: Dictionary containing target information
            output_filename: Name of the output YAML file
        """
        sequences = []
        chain_id_counter = ord("A")  # Start with 'A'

        # Add bait entry
        if bait_entry["entry_type"] == "ccd_code":
            sequences.append(
                {
                    "ligand": {
                        "id": chr(chain_id_counter),
                        "ccd": bait_entry["sequence"],
                    }
                }
            )
            chain_id_counter += 1
        elif bait_entry["entry_type"] == "uniprot":
            sequences.append(
                {
                    "protein": {
                        "id": chr(chain_id_counter),
                        "sequence": bait_entry["sequence"],
                    }
                }
            )
            chain_id_counter += 1
        elif bait_entry["entry_type"] == "fasta_file":
            # Handle multiple sequences from FASTA file
            for seq in bait_entry["sequence"]:
                sequences.append(
                    {"protein": {"id": chr(chain_id_counter), "sequence": seq}}
                )
                chain_id_counter += 1

        # Add target entry
        if target_entry["entry_type"] == "ccd_code":
            sequences.append(
                {
                    "ligand": {
                        "id": chr(chain_id_counter),
                        "ccd": target_entry["sequence"],
                    }
                }
            )
            chain_id_counter += 1
        elif target_entry["entry_type"] == "uniprot":
            sequences.append(
                {
                    "protein": {
                        "id": chr(chain_id_counter),
                        "sequence": target_entry["sequence"],
                    }
                }
            )
            chain_id_counter += 1
        elif target_entry["entry_type"] == "fasta_file":
            # Handle multiple sequences from FASTA file
            for seq in target_entry["sequence"]:
                sequences.append(
                    {"protein": {"id": chr(chain_id_counter), "sequence": seq}}
                )
                chain_id_counter += 1

        # Create the YAML structure
        structure = self.base_structure.copy()
        structure["sequences"] = sequences

        # Write to file
        with open(output_filename, "w") as f:
            yaml.dump(structure, f, default_flow_style=False, sort_keys=False)

        print(f"Created: {output_filename}")

    def generate_all_combinations(self, data, output_dir="."):
        """
        Generate YAML files for all bait-target combinations.

        Args:
            data: List of dictionaries containing entry information
            output_dir: Directory to save the YAML files
        """
        # Create output directory if it doesn't exist
        os.makedirs(output_dir, exist_ok=True)

        # Find bait and non-bait entries
        bait_entries = [entry for entry in data if entry["bait"] == "1"]
        target_entries = [entry for entry in data if entry["bait"] == "0"]

        print(
            f"Found {len(bait_entries)} bait entry(ies) and {len(target_entries)} target entries"
        )
        print(f"Generating {len(bait_entries) * len(target_entries)} YAML files...\n")

        # Generate all combinations
        file_count = 0
        for bait in bait_entries:
            for target in target_entries:
                # Create a descriptive filename
                bait_name = bait["entry"].replace(":", "_").replace(".", "_")
                target_name = target["entry"].replace(":", "_").replace(".", "_")
                filename = os.path.join(
                    output_dir, f"{bait_name}_vs_{target_name}.yaml"
                )

                self.create_boltz_yaml(bait, target, filename)
                file_count += 1

        print(
            f"\n✓ Successfully generated {file_count} YAML files in '{output_dir}/' directory"
        )

    def run(self):
        """Convert TSV to Boltz FASTA inputs."""
        # Build Boltz dict
        for item in self.tsv_dict:
            item["entry_type"] = get_entry_type(item["entry"])
            if item["entry_type"] in ("ccd_code", "smiles"):
                item["sequence"] = item["entry"].split(":", 1)[1]
            if item["entry_type"] == "fasta_file":
                header, seq = process_fasta(item["entry"], self.workdir)
                item["entry"] = header
                item["sequence"] = seq

        # Fetch sequences from uniprot
        uniprot_ids = [
            item["entry"] for item in self.tsv_dict if item["entry_type"] == "uniprot"
        ]
        fetcher = UniprotFetcher()
        results = fetcher.fetch_uniprot_sequences_batch(uniprot_ids)

        # Inner join on
        lookup = {key["entry"]: key for key in results}
        merged = [{**d, **lookup.get(d["entry"], {})} for d in self.tsv_dict]

        self.generate_all_combinations(merged)

        # print(processed)
