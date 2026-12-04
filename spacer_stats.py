from Bio import SeqIO
import pandas as pd
import glob
import os

summary = []
spacers = []

files = glob.glob("*.gb") + glob.glob("*.gbk")

for file in files:

    record = SeqIO.read(file, "genbank")

    species = record.annotations.get("organism", os.path.splitext(file)[0])
    genome_size = len(record.seq)

    genes = []

    for feature in record.features:

        if feature.type == "gene":

            start = int(feature.location.start) + 1
            end = int(feature.location.end)

            gene_name = feature.qualifiers.get(
                "gene",
                ["unknown"]
            )[0]

            genes.append((start, end, gene_name))

    genes.sort(key=lambda x: x[0])

    total_spacer = 0
    largest_spacer = 0
    num_spacers = 0

    for i in range(len(genes)-1):

        start1, end1, gene1 = genes[i]
        start2, end2, gene2 = genes[i+1]

        spacer = start2 - end1 - 1

        if spacer > 0:

            spacers.append({
                "Species": species,
                "Upstream_gene": gene1,
                "Downstream_gene": gene2,
                "Spacer_bp": spacer
            })

            total_spacer += spacer
            num_spacers += 1

            if spacer > largest_spacer:
                largest_spacer = spacer

    spacer_percent = (
        total_spacer / genome_size
    ) * 100

    summary.append({
        "Species": species,
        "Genome_size": genome_size,
        "Num_genes": len(genes),
        "Num_spacers": num_spacers,
        "Total_spacer_bp": total_spacer,
        "Largest_spacer": largest_spacer,
        "Spacer_percent": round(spacer_percent, 2)
    })

summary_df = pd.DataFrame(summary)
spacer_df = pd.DataFrame(spacers)

summary_df.to_excel(
    "mitogenome_spacer_summary.xlsx",
    index=False
)

spacer_df.to_excel(
    "all_intergenic_spacers.xlsx",
    index=False
)

print("Finished!")
