from typing import Union, Dict, List, Tuple
from pathlib import Path
import yaml


class IndentedDumper(yaml.Dumper):
    def increase_indent(self, flow=False, indentless=False):
        return super(IndentedDumper, self).increase_indent(flow, False)


def read_tsv(filepath: Union[str, Path]) -> List[Dict[str, str]]:
    """
    Read a TSV file with one or two columns into a list.
    First line must be header: either "entry" or "entry" and "bait" (case-insensitive).

    Args:
        filepath: Path to the TSV file

    Returns:
        - If one column: list of values
        - If two columns: list of tuples (col1, col2)

    Raises:
        ValueError: If header doesn't match expected format
    """
    result = []

    with open(filepath, "r", encoding="utf-8") as f:
        # Read and validate header
        header_line = f.readline().strip()
        headers = [
            h.strip().strip('"').strip("'").lower() for h in header_line.split("\t")
        ]

        # Validate headers
        if headers == ["entry"]:
            num_cols = 1
        elif headers == ["entry", "bait"]:
            num_cols = 2
        else:
            raise ValueError(
                f"Invalid header. Expected 'entry' or 'entry' and 'bait', got: {header_line}"
            )

        # Read data rows
        for line in f:
            parts = line.strip().split("\t")
            parts = [p.strip().strip('"').strip("'") for p in parts]

            # Skip empty lines
            if not line.strip():
                continue

            if num_cols == 1 and len(parts) == 1:
                result.append({"entry": parts[0]})
            elif num_cols == 2 and len(parts) == 2:
                result.append({"entry": parts[0], "bait": parts[1]})
            else:
                raise ValueError(
                    f"Expected {num_cols} column(s) but found {len(parts)} in line: {line.strip()}"
                )

    return result


def process_fasta(fasta_file: str, workdir: str) -> Tuple[str, List[str]]:
    """Process a FASTA file and return combined header and list of sequences.
    Args:
        fasta_file: Path to FASTA file
        workdir: Working directory for relative paths
    Returns:
        Tuple containing combined header and list of sequences
    """
    # [{entry, sequence}, {entry, sequence}]
    fa = read_fasta(fasta_file, workdir)
    # Extract entries and join with underscore
    entries = [item["entry"] for item in fa]
    header = "_".join(entries)

    # Extract sequences into a list
    seq = [item["sequence"] for item in fa]

    return (header, seq)


def read_fasta(
    fasta_file: Union[str, Path], workdir: Union[str, Path] = "."
) -> List[Dict[str, str]]:
    """Read a FASTA file and return the sequence(s).

    Args:
        fasta_file: Path to FASTA file
        workdir: Working directory for relative paths
    Returns:
        List of dictionaries with 'entry' and 'sequence' keys
    Raises:
        FileNotFoundError: If the FASTA file is not found
        ValueError: If the FASTA file is improperly formatted
    """
    fasta_path = Path(workdir) / Path(fasta_file)
    try:
        with open(fasta_path, "r") as f:
            lines = f.readlines()

        sequences = []
        current_header = None
        current_sequence = ""

        for line in lines:
            line = line.strip()
            if line.startswith(">"):
                # Save previous sequence if exists
                if current_header is not None:
                    sequences.append(
                        {"entry": current_header, "sequence": current_sequence}
                    )

                # Start new sequence
                current_header = line.removeprefix(">").split(" ")[
                    0
                ]  # Remove '>' prefix and only take first part of the name
                current_sequence = ""
            elif line:  # Non-empty sequence line
                current_sequence += line

        # Save last sequence
        if current_header is not None:
            sequences.append({"entry": current_header, "sequence": current_sequence})

        if len(sequences) == 0:
            raise ValueError(f"FASTA file {fasta_path} contains no entries.")

        # Check for empty sequences
        for header, seq in sequences:
            if not seq:
                raise ValueError(
                    f"FASTA file {fasta_path} contains empty sequence for entry '{header}'."
                )

        return sequences

    except FileNotFoundError:
        raise FileNotFoundError(f"FASTA file {fasta_path} not found.")
    except Exception as e:
        raise RuntimeError(f"Error reading FASTA file {fasta_path}: {e}")


def is_dna_sequence(sequence: str) -> bool:
    """Check if sequence is DNA."""
    dna_chars = set("ATCGN")
    sequence_chars = set(sequence.upper())
    return len(sequence_chars - dna_chars) == 0 and "U" not in sequence.upper()


def is_rna_sequence(sequence: str) -> bool:
    """Check if sequence is RNA."""
    rna_chars = set("AUCGN")
    sequence_chars = set(sequence.upper())
    return len(sequence_chars - rna_chars) == 0 and "T" not in sequence.upper()


def get_entry_type(entry: str) -> str:
    """Determine the entry type."""
    import re

    # Check for FASTA files
    if entry.endswith(".fasta") or entry.endswith(".fa"):
        return "fasta_file"

    # Check for CCD codes (3-letter codes, sometimes with numbers)
    if re.match(r"^CCD:", entry):
        return "ccd_code"

    # Check for SMILES (contains chemical notation characters)
    if re.match(r"^SMILES:", entry):
        return "smiles"

    # Default to uniprot
    return "uniprot"
