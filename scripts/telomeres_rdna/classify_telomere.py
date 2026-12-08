import pandas as pd

hits = pd.read_csv("telomere_hits.tsv", sep="\t")
fai = pd.read_csv("mcap_pseudochr.fa.fai", sep="\t", header=None,
                   names=["seqID", "length", "offset", "linebases", "linewidth"])
lengths = fai.set_index("seqID")["length"].to_dict()
WINDOW = 100_000

def classify(row):
    L = lengths[row["seqID"]]
    if row["start"] <= WINDOW:
        return "terminal_5prime"
    elif (L - row["end"]) <= WINDOW:
        return "terminal_3prime"
    return "internal"

hits["classification"] = hits.apply(classify, axis=1)
summary = hits.groupby(["seqID", "classification"]).size().unstack(fill_value=0)
summary.to_csv("telomere_summary_for_TableS9.tsv", sep="\t")
print(summary)
