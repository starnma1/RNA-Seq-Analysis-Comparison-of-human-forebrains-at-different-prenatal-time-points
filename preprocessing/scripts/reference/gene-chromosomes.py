import re
from pathlib import Path

index = Path(__file__).resolve().parents[3] / "index"
with (index / "reference_genome/gencode.v50.basic.annotation.gtf").open(encoding="utf-8") as gtf, \
        (index / "gene_chromosomes.tsv").open("w", encoding="utf-8") as output:
    print("gene_id\tchromosome", file=output)
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[2] == "gene":
            gene_id = re.search(r'(?:^|;\s*)gene_id "([^"]+)"', fields[8]).group(1)
            print(f"{gene_id}\t{fields[0]}", file=output)
