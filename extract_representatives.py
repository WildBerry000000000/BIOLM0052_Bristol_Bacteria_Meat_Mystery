from Bio import SeqIO
import csv

with open("representatives.csv", newline="") as f:
    representatives = list(csv.DictReader(f))

original_sequences = {
    record.id: record
    for record in SeqIO.parse("combined.fasta", "fasta")
}

selected = []

for item in representatives:
    sequence_name = item["Sequence"]

    if sequence_name not in original_sequences:
        print("Sequence not found:", sequence_name)
        continue

    record = original_sequences[sequence_name]
    record.id = "Cluster_" + item["Cluster"] + "_" + sequence_name
    record.description = ""
    selected.append(record)

SeqIO.write(selected, "representatives_unaligned.fasta", "fasta")

print("Unaligned representative sequences created:", len(selected))

for record in selected:
    print(record.id, "Length:", len(record.seq))
