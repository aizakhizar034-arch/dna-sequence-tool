import io
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

def parse_fasta(text):
    records = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            parts = line[1:].split(maxsplit=1)
            records.append({
                "id": parts[0] if parts else "unknown",
                "description": parts[1] if len(parts) > 1 else "",
                "sequence": ""
            })
        elif line and records:
            records[-1]["sequence"] += line.upper()
    return records


def invalid_bases(seq):
    return sorted(set(seq) - set("ATGC"))


def composition(seq):
    return {base: seq.count(base) for base in "ATGC"}


def gc_content(seq):
    if not seq:
        return 0
    return round((seq.count("G") + seq.count("C")) / len(seq) * 100, 2)


def at_content(seq):
    if not seq:
        return 0
    return round((seq.count("A") + seq.count("T")) / len(seq) * 100, 2)


# Standard genetic code: bases in T, C, A, G order
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(BASES)
               for j, b in enumerate(BASES)
               for k, c in enumerate(BASES)}


def complement(seq):
    return seq.translate(str.maketrans("ATGC", "TACG"))


def reverse_complement(seq):
    return complement(seq)[::-1]


def transcribe(seq):
    return seq.replace("T", "U")


def translate(seq):
    # Reading frame 1; "*" means stop codon
    return "".join(CODON_TABLE[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3))


def find_codons(seq, codons):
    # All three forward frames; positions start from 1
    return [(seq[i:i + 3], i + 1) for i in range(len(seq) - 2) if seq[i:i + 3] in codons]


def find_motif(seq, motif):
    return [i + 1 for i in range(len(seq) - len(motif) + 1) if seq.startswith(motif, i)]


def identity(a, b):
    # Position by position comparison (no alignment)
    same = sum(x == y for x, y in zip(a, b))
    return round(same / max(len(a), len(b)) * 100, 2)


def analysis_text(r, motif):
    s = r["sequence"]
    head = f"ID: {r['id']}\nDescription: {r['description']}\n"
    if not s or invalid_bases(s):
        return head + f"Invalid sequence: {invalid_bases(s) or 'empty'}\n"
    lines = [f"Length: {len(s)}", f"Composition: {composition(s)}",
             f"GC %: {gc_content(s)}", f"AT %: {at_content(s)}",
             f"Complement: {complement(s)}", f"Reverse complement: {reverse_complement(s)}",
             f"RNA: {transcribe(s)}", f"Protein: {translate(s)}",
             f"Start codons: {find_codons(s, ['ATG'])}",
             f"Stop codons: {find_codons(s, ['TAA', 'TAG', 'TGA'])}"]
    if motif:
        lines.append(f"Motif {motif} positions: {find_motif(s, motif) or 'not found'}")
    return head + "\n".join(lines) + "\n"


def bar_figure(data, title, stacked=False):
    fig, ax = plt.subplots(figsize=(8, 3.5))
    data.plot(kind="bar", stacked=stacked, ax=ax, rot=0)
    ax.set_title(title)
    ax.set_xlabel("")
    fig.tight_layout()
    return fig


def show_chart(number, title, data, stacked=False):
    st.header(f"{number}. {title}")
    fig = bar_figure(data, title, stacked)
    st.pyplot(fig)
    png = io.BytesIO()
    fig.savefig(png, format="png", dpi=150)
    st.download_button(f"Download {title} Chart", png.getvalue(), f"chart{number}.png", "image/png")
    plt.close(fig)


def make_pdf(report, charts):
    from matplotlib.backends.backend_pdf import PdfPages
    out = io.BytesIO()
    lines = [part for line in report.splitlines() for part in (textwrap.wrap(line, 85) or [""])]
    with PdfPages(out) as pdf:
        for i in range(0, len(lines), 60):
            page = plt.figure(figsize=(8.27, 11.69))
            page.text(0.06, 0.96, "\n".join(lines[i:i + 60]), va="top", family="monospace", fontsize=9)
            pdf.savefig(page)
            plt.close(page)
        for title, data, stacked in charts:
            fig = bar_figure(data, title, stacked)
            pdf.savefig(fig)
            plt.close(fig)
    return out.getvalue()


st.set_page_config(page_title="FASTA Sequence Analyzer", layout="wide")
st.title("FASTA Sequence Analyzer")
upload = st.sidebar.file_uploader("Upload a FASTA file", type=["fasta", "fa", "fna"])
motif = st.sidebar.text_input("Motif", "ATG").strip().upper()

if not upload:
    st.info("Please upload a FASTA file from the side panel.")
    st.stop()

records = parse_fasta(upload.getvalue().decode("utf-8-sig", errors="replace"))
good = [r for r in records if r["sequence"] and not invalid_bases(r["sequence"])]

summary = []
for r in records:
    s = r["sequence"]
    valid = r in good
    summary.append({"Sequence ID": r["id"], "Description": r["description"], "Length": len(s),
                    **composition(s),
                    "GC Content (%)": gc_content(s) if valid else None,
                    "AT Content (%)": at_content(s) if valid else None,
                    "Validation": "Valid" if valid else f"Invalid {invalid_bases(s)}"})
summary = pd.DataFrame(summary)

st.header("1. Sequence Summary")
st.dataframe(summary, hide_index=True)
if not good:
    st.error("No valid DNA sequence found.")
    st.stop()
c1, c2, c3 = st.columns(3)
total = sum(len(r["sequence"]) for r in good)
c1.metric("Total Sequences", len(records))
c2.metric("Total Nucleotides", total)
c3.metric("Average Length", round(total / len(good), 1))

table = summary[summary["Validation"] == "Valid"].set_index("Sequence ID")
charts = [("Nucleotide Composition", table[list("ATGC")], True),
          ("GC Content Comparison", table["GC Content (%)"], False),
          ("AT Content Comparison", table["AT Content (%)"], False),
          ("Sequence Length Distribution", table["Length"], False)]
for number, (title, data, stacked) in enumerate(charts, start=2):
    show_chart(number, title, data, stacked)

st.header("6. Individual Sequence Analysis")
motif_rows = []
for r in good:
    s = r["sequence"]
    positions = find_motif(s, motif) if motif else []
    motif_rows.append({"Sequence ID": r["id"], "Motif": motif, "Count": len(positions),
                       "Positions": ", ".join(map(str, positions))})
    with st.expander(f"Sequence: {r['id']}"):
        st.write("Description:", r["description"])
        for title, value in [("Original DNA", s), ("Complement DNA", complement(s)),
                             ("Reverse Complement", reverse_complement(s)),
                             ("RNA Transcription", transcribe(s)),
                             ("Protein Translation", translate(s))]:
            st.subheader(title)
            st.code(value, language=None, wrap_lines=True)
        st.subheader("Start and Stop Codons")
        st.write("Start codons:", str(find_codons(s, ["ATG"])))
        st.write("Stop codons:", str(find_codons(s, ["TAA", "TAG", "TGA"])))
        st.subheader("Motif Search")
        if positions:
            st.success(f"Motif found at positions: {positions}")
        else:
            st.warning("Motif not found")

st.header("7. Sequence Comparison")
rows, alignments = [], []
for i, a in enumerate(good):
    for b in good[i + 1:]:
        x, y = a["sequence"], b["sequence"]
        matches = sum(p == q for p, q in zip(x, y))
        rows.append({"Sequence 1": a["id"], "Sequence 2": b["id"], "Matches": matches,
                     "Mismatches": min(len(x), len(y)) - matches,
                     "Length Difference": abs(len(x) - len(y)), "Identity (%)": identity(x, y)})
        marks = "".join("|" if p == q else " " for p, q in zip(x, y))
        view = "\n\n".join(f"{x[k:k + 60]}\n{marks[k:k + 60]}\n{y[k:k + 60]}"
                           for k in range(0, max(len(x), len(y)), 60))
        alignments.append((f"{a['id']} vs {b['id']}", view))
if rows:
    st.dataframe(pd.DataFrame(rows), hide_index=True)
    st.subheader("Sequence Alignments (position by position, no gaps)")
    for name, view in alignments:
        with st.expander(name):
            st.code(view, language=None)
else:
    st.info("Need at least 2 valid sequences.")

compare = "\n".join(f"{r['Sequence 1']} vs {r['Sequence 2']}: {r['Identity (%)']}% identity" for r in rows)
report = (f"FASTA file: {upload.name}\nNumber of sequences: {len(records)}\n\n"
          + "\n".join(analysis_text(r, motif) for r in records)
          + f"\nSequence comparison\n{compare}\n")

st.header("8. Download Analysis Reports")
st.download_button("Download Sequence Summary CSV", summary.to_csv(index=False), "summary.csv")
st.download_button("Download Motif Analysis CSV", pd.DataFrame(motif_rows).to_csv(index=False), "motif.csv")
st.download_button("Download TXT Report", report, "report.txt")
st.download_button("Download Complete PDF Report", make_pdf(report, charts), "report.pdf", "application/pdf")
