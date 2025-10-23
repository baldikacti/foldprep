fasta_file = "examples/example_fa1.fasta"

with open(fasta_file, 'r') as f:
    lines = f.readlines()

sequences = {}
current_header = None
current_sequence = ""
            
for line in lines:
    line = line.strip()
    if line.startswith('>'):
        # Save previous sequence if exists
        if current_header is not None:
            sequences[current_header] = current_sequence
                
        # Start new sequence
        current_header = line.removeprefix('>').split(" ")[0]  # Remove '>' prefix and only take first part of the name
        current_sequence = ""
    elif line:  # Non-empty sequence line
        current_sequence += line

# Save last sequence
if current_header is not None:
    sequences[current_header] = current_sequence    
print(sequences)