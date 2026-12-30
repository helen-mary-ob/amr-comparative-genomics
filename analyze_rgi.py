"""Compare antibiotic resistance genes (CARD RGI results) across bacterial genomes.

How to use: put this file in the same folder as your RGI .txt result files,
then run:  py analyze_rgi.py
It makes a folder called 'output' with tables and figures.
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # save figures as files
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

HERE = Path(__file__).parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)


def species_from_name(name):
    """Guess the species from the file name."""
    name = name.lower()
    if "coli" in name:
        return "E. coli"
    if "kleb" in name or "pneumon" in name:
        return "K. pneumoniae"
    if "pseudo" in name or "aerug" in name:
        return "P. aeruginosa"
    return "Unknown"


# 1. Read every RGI result table and join them into one big table
tables = []
for path in sorted(HERE.glob("*.txt")):
    if "GCF_" not in path.name:
        continue
    df = pd.read_csv(path, sep="\t")
    if "Best_Hit_ARO" not in df.columns:
        print("Skipping (not an RGI table):", path.name)
        continue
    accession = re.search(r"GCF_\d+\.\d", path.name).group()
    species = species_from_name(path.name)
    df["species"] = species
    df["genome"] = f"{species} {accession}"
    tables.append(df)
    print(f"Read {path.name[:60]}...  {len(df)} hits  ({species})")

if not tables:
    raise SystemExit("No RGI .txt files found. Put this script in the folder with them.")

hits = pd.concat(tables, ignore_index=True)
hits = hits.rename(columns={"Best_Hit_ARO": "gene", "Drug Class": "drug_class",
                            "AMR Gene Family": "gene_family",
                            "Resistance Mechanism": "mechanism"})
hits.to_csv(OUT / "all_hits.csv", index=False)

# 2. Summary per genome: how many hits and how many different genes
summary = hits.groupby(["species", "genome"]).agg(
    total_hits=("gene", "size"),
    different_genes=("gene", "nunique"),
    perfect_hits=("Cut_Off", lambda s: (s == "Perfect").sum()),
    strict_hits=("Cut_Off", lambda s: (s == "Strict").sum()),
).reset_index()
summary.to_csv(OUT / "summary_per_genome.csv", index=False)
print("\n", summary.to_string(index=False))

# 3. Gene presence (1) / absence (0) table: rows = genes, columns = genomes
genome_order = summary.sort_values(["species", "genome"])["genome"].tolist()
presence = (hits.assign(found=1)
            .pivot_table(index="gene", columns="genome", values="found",
                         aggfunc="max", fill_value=0)[genome_order])
presence["genomes_with_gene"] = presence.sum(axis=1)
presence.sort_values("genomes_with_gene", ascending=False).to_csv(OUT / "gene_presence_absence.csv")

# 4. Genes shared by all 9 genomes vs. found in only one species
by_species = hits.groupby("gene")["species"].nunique()
print("\nGenes found in all species:", int((by_species == hits.species.nunique()).sum()))
print("Genes found in only one species:", int((by_species == 1).sum()))

# 5. Figure 1: heatmap of gene families (number of hits per family and genome)
def short_name(name, max_len=48):
    """Shorten very long gene family names so the figure stays readable."""
    for long, short in {
        "resistance-nodulation-cell division (RND)": "RND",
        "major facilitator superfamily (MFS)": "MFS",
        "ATP-binding cassette (ABC)": "ABC",
        "small multidrug resistance (SMR)": "SMR",
        "antibiotic efflux pump": "efflux pump",
        "General Bacterial Porin with reduced permeability to": "porin:",
    }.items():
        name = re.sub(re.escape(long), short, name, flags=re.IGNORECASE)
    return name if len(name) <= max_len else name[: max_len - 1] + "..."


fam = (hits.groupby(["gene_family", "genome"]).size().unstack(fill_value=0)
       .reindex(columns=genome_order, fill_value=0))
fam = fam.loc[fam.sum(axis=1).sort_values(ascending=False).index[:30]]
fam.to_csv(OUT / "gene_family_counts.csv")  # full family names are kept in this table
fam.index = [short_name(n) for n in fam.index]
plt.figure(figsize=(11, 10))
sns.heatmap(fam, annot=True, fmt="d", cmap="YlOrRd", cbar_kws={"label": "Number of hits"})
plt.title("AMR gene families per genome (top 30)")
plt.xlabel("")
plt.ylabel("")
plt.savefig(OUT / "heatmap_gene_families.png", dpi=150, bbox_inches="tight")
plt.close()

# 6. Figure 2: heatmap of drug classes (a gene can be linked to SEVERAL classes,
#    so these numbers add up to more than the number of genes)
classes = (hits.assign(drug_class=hits.drug_class.str.split("; ")).explode("drug_class")
           .groupby(["drug_class", "genome"])["gene"].nunique().unstack(fill_value=0)
           .reindex(columns=genome_order, fill_value=0))
classes = classes.loc[classes.sum(axis=1).sort_values(ascending=False).index[:15]]
classes.to_csv(OUT / "drug_class_counts.csv")
plt.figure(figsize=(11, 8))
sns.heatmap(classes, annot=True, fmt="d", cmap="YlGnBu",
            cbar_kws={"label": "Genes linked to the drug class"})
plt.title("Genes linked to each drug class (top 15 classes)\n"
          "one gene can be linked to several classes")
plt.xlabel("")
plt.ylabel("")
plt.savefig(OUT / "drug_classes.png", dpi=150, bbox_inches="tight")
plt.close()

# 7. Figure 3: number of different genes per genome, coloured by species
plt.figure(figsize=(10, 6))
ax = sns.barplot(data=summary, x="genome", y="different_genes", hue="species", dodge=False)
for i, genome in enumerate([t.get_text() for t in ax.get_xticklabels()]):
    value = int(summary.loc[summary.genome == genome, "different_genes"].iloc[0])
    ax.text(i, value + summary.different_genes.max() * 0.01, str(value), ha="center", va="bottom", fontsize=10)
plt.ylim(0, summary.different_genes.max() * 1.15)  # room for the number labels
plt.xticks(rotation=75, ha="right")
plt.xlabel("")
plt.ylabel("Different resistance genes (Perfect + Strict)")
plt.legend(title="Species", bbox_to_anchor=(1.02, 1), loc="upper left")
plt.savefig(OUT / "genes_per_genome.png", dpi=150, bbox_inches="tight")
plt.close()

print("\nDone. Open the 'output' folder.")
