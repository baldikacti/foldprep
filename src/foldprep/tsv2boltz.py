import yaml
from pathlib import Path

from foldprep.utils import read_tsv, process_fasta, get_entry_type, IndentedDumper
from foldprep.uniprotfetcher import UniprotFetcher
from foldprep.generator import OutputGenerator


class BoltzConverter(OutputGenerator):
    file_type = "yaml"

    def __init__(self, tsv_file: str, workdir: str = ".", outdir: str = ".") -> None:
        self.workdir = Path(workdir)
        self.outdir = Path(outdir)
        self.tsv_dict = read_tsv(tsv_file)
        self.base_structure = {"version": 1, "sequences": []}

    def create_output(self, bait_entry, target_entry=None, output_filename=None):
        """
        Create a Boltz YAML file for a bait entry, optionally with a target entry.

        Args:
            bait_entry: Dictionary containing bait information
            target_entry: Dictionary containing target information (optional)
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

        # Add target entry if provided
        if target_entry is not None:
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
            yaml.dump(
                structure,
                f,
                default_flow_style=False,
                sort_keys=False,
                Dumper=IndentedDumper,
            )

        print(f"Created: {output_filename}")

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

        if all("bait" in d for d in merged):
            self.generate_all_combinations(merged)
        else:
            self.generate_from_single(merged)
