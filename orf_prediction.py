from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
import csv

input_file = "representatives_unaligned.fasta"
output_file = "predicted_proteins.fasta"
report_file = "orf_report.csv"

table = CodonTable.unambiguous_dna_by_id[11]

start_codons = set(table.start_codons)
stop_codons = set(table.stop_codons)


def find_orfs(sequence):
    candidates = []

    for strand, dna in [
        ("+", str(sequence).upper()),
        ("-", str(sequence.reverse_complement()).upper())
    ]:

        for frame in range(3):

            for start in range(frame, len(dna) - 2, 3):

                if dna[start:start + 3] not in start_codons:
                    continue

                for end in range(start + 3, len(dna) - 2, 3):

                    codon = dna[end:end + 3]

                    if codon in stop_codons:

                        coding_sequence = dna[start:end + 3]

                        protein = str(
                            Seq(coding_sequence).translate(
                                table=11,
                                cds=True
                            )
                        )

                        candidates.append({
                            "strand": strand,
                            "frame": frame + 1,
                            "start": start + 1,
                            "end": end + 3,
                            "length": len(coding_sequence),
                            "protein": protein
                        })

                        break

    return candidates


protein_records = []
report_rows = []

for record in SeqIO.parse(input_file, "fasta"):

    orfs = find_orfs(record.seq)

    if not orfs:
        print("No complete ORF found:", record.id)
        continue

    best_orf = max(orfs, key=lambda x: x["length"])

    protein_id = "Cluster_" + record.id.split("_")[1]

    protein_records.append(
        SeqIO.SeqRecord(
            Seq(best_orf["protein"]),
            id=protein_id,
            description=record.id
        )
    )

    report_rows.append({
        "Sequence": record.id,
        "Protein_ID": protein_id,
        "Strand": best_orf["strand"],
        "Frame": best_orf["frame"],
        "Start": best_orf["start"],
        "End": best_orf["end"],
        "ORF_length_bp": best_orf["length"],
        "Protein_length_aa": len(best_orf["protein"])
    })

    print(
        f"{record.id}: "
        f"{best_orf['length']} bp, "
        f"{len(best_orf['protein'])} amino acids"
    )


SeqIO.write(protein_records, output_file, "fasta")

with open(report_file, "w", newline="") as csvfile:
    if report_rows:
        writer = csv.DictWriter(
            csvfile,
            fieldnames=report_rows[0].keys()
        )
        writer.writeheader()
        writer.writerows(report_rows)

print("\nORF prediction completed.")
print("Proteins found:", len(protein_records))
print("Protein FASTA:", output_file)
print("ORF report:", report_file)

