from Bio import SeqIO
import csv
import matplotlib.pyplot as plt
import os
# PIPELINE PARAMETERS
INPUT_FASTA = "Capza2_sequence.fasta.txt"
OUTPUT_DIR = "results"
CSV_REPORT = "fasta_report.csv"
GC_CHART = "gc_content_chart.png"

os.makedirs(OUTPUT_DIR, exist_ok=True)
# DNA FASTA ANALYSIS

print("DNA FASTA SEQUENCE ANALYZER")

file_path = input(
    f"Enter FASTA file path [{INPUT_FASTA}]: "
).strip().strip('"') or INPUT_FASTA

if not os.path.isfile(file_path):
    print("File not found!")
    raise SystemExit

results = []

# READ FASTA FILE

for record in SeqIO.parse(file_path, "fasta"):

    sequence = str(record.seq).upper()

    length = len(sequence)

    A = sequence.count("A")
    T = sequence.count("T")
    G = sequence.count("G")
    C = sequence.count("C")

    gc = ((G + C) / length * 100) if length > 0 else 0

    invalid = set(sequence) - set("ATGC")

    status = "Invalid DNA" if invalid else "Valid DNA"

    print("\nSequence ID:", record.id)
    print("Length:", length)
    print("A:", A)
    print("T:", T)
    print("G:", G)
    print("C:", C)
    print("GC Content:", round(gc, 2), "%")
    print("Status:", status)

    if invalid:
        print("Invalid characters:", invalid)

    # STORE RESULTS

    results.append([
        record.id,
        length,
        A,
        T,
        G,
        C,
        round(gc, 2),
        status
    ])

if not results:
    print("No FASTA sequences found!")
    raise SystemExit

# SAVE CSV REPORT

with open("fasta_report.csv", "w", newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "Sequence ID", "Length",
        "A", "T", "G", "C",
        "GC Content", "Status"
    ])

    writer.writerows(results)

print("\nCSV report saved successfully!")

# GC CONTENT BAR CHART

names = [row[0] for row in results]
gc_values = [row[6] for row in results]

plt.figure(figsize=(8, 5))
plt.bar(names, gc_values)
plt.title("DNA GC Content")
plt.xlabel("Sequence ID")
plt.ylabel("GC Content (%)")
plt.ylim(0, 100)
plt.xticks(rotation=45)
plt.tight_layout()
plt.savefig(os.path.join(OUTPUT_DIR, GC_CHART))

# NUCLEOTIDE PIE CHART

A_total = sum(row[2] for row in results)
T_total = sum(row[3] for row in results)
G_total = sum(row[4] for row in results)
C_total = sum(row[5] for row in results)

total = A_total + T_total + G_total + C_total

if total > 0:

    plt.figure(figsize=(7, 7))

    plt.pie(
        [A_total, T_total, G_total, C_total],
        labels=["A", "T", "G", "C"],
        autopct="%1.1f%%",
        startangle=90
    )

    plt.title("DNA Nucleotide Composition")
    plt.savefig(os.path.join(OUTPUT_DIR, "nucleotide_composition.png"))

print("\nAll reports and charts saved successfully!")

plt.show()

print("\nDNA ANALYSIS COMPLETED!")
