import yaml
from pathlib import Path

from foldprep.utils import (
    read_tsv,
    process_fasta,
    get_entry_type,
    IndentedDumper,
    is_rna_sequence,
    is_dna_sequence,
)
from foldprep.uniprotfetcher import UniprotFetcher
from foldprep.generator import OutputGenerator


class BoltzConverter(OutputGenerator):
    """Convert inputs from TSV to Boltz YAML format."""

    file_type = "yaml"

    def __init__(
        self,
        tsv_file: str,
        workdir: str = ".",
        outdir: str = ".",
        pool_mode: bool = False,
    ) -> None:
        self.workdir = Path(workdir)
        self.outdir = Path(outdir)
        self.pool_mode = pool_mode
        self.tsv_dict = read_tsv(tsv_file)
        self.base_structure = {"version": 1, "sequences": []}

    def create_output(self, entries, output_filename=None):
        """
        Create a Boltz YAML file for any number of entries.

        Args:
            entries: List of dictionaries containing entry information
            output_filename: Name of the output YAML file
        """
        sequences = []
        chain_id_counter = ord("A")  # Start with 'A'

        # Process each entry
        for entry in entries:
            if entry["entry_type"] == "ccd_code":
                sequences.append(
                    {
                        "ligand": {
                            "id": chr(chain_id_counter),
                            "ccd": entry["sequence"],
                        }
                    }
                )
                chain_id_counter += 1
            elif entry["entry_type"] == "uniprot":
                sequences.append(
                    {
                        "protein": {
                            "id": chr(chain_id_counter),
                            "sequence": entry["sequence"],
                        }
                    }
                )
                chain_id_counter += 1
            elif entry["entry_type"] == "fasta_file":
                # Handle multiple sequences from FASTA file
                for seq in entry["sequence"]:
                    if is_dna_sequence(seq):
                        sequences.append(
                            {"dna": {"id": chr(chain_id_counter), "sequence": seq}}
                        )
                    elif is_rna_sequence(seq):
                        sequences.append(
                            {"rna": {"id": chr(chain_id_counter), "sequence": seq}}
                        )
                    else:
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

        # Inner join on entry
        lookup = {key["entry"]: key for key in results}
        merged = [{**d, **lookup.get(d["entry"], {})} for d in self.tsv_dict]

        # Add key for length of sequences if single entry and sum of lengths if multiple
        for res in merged:
            if isinstance(res["sequence"], list):
                res["length"] = sum(len(s) for s in res["sequence"])
            else:
                res["length"] = len(res["sequence"])

        # Generate output files
        if all("bait" in d for d in merged):
            self.generate_all_combinations(merged)
        else:
            self.generate_from_single(merged)
