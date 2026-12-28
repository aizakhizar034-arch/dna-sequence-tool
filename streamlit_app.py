import html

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


st.title("FASTA Sequence Analyzer")
upload = st.sidebar.file_uploader("Upload a FASTA file", type=["fasta", "fa", "fna"])
motif = st.sidebar.text_input("Motif", "ATG").strip().upper()
page = st.sidebar.radio("Menu", ["Results", "Charts", "Download"])

if not upload:
    st.info("Please upload a FASTA file from the side panel.")

if upload:
    records = parse_fasta(upload.getvalue().decode("utf-8-sig", errors="replace"))
    good = [r for r in records if r["sequence"] and not invalid_bases(r["sequence"])]
    pairs = [f"{a['id']} vs {b['id']}: {identity(a['sequence'], b['sequence'])}% identity"
             for i, a in enumerate(good) for b in good[i + 1:]]
    compare = "\n".join(pairs) or "Need at least 2 valid sequences."
    report = (f"FASTA file: {upload.name}\nNumber of sequences: {len(records)}\n\n"
              + "\n".join(analysis_text(r, motif) for r in records)
              + f"\nSequence comparison\n{compare}\n")

    if page == "Results":
        st.subheader("Results")
        st.code(report, language=None, wrap_lines=True)

    if good:
        table = pd.DataFrame([{"id": r["id"], "description": r["description"],
                               "length": len(r["sequence"]), **composition(r["sequence"]),
                               "GC%": gc_content(r["sequence"]), "AT%": at_content(r["sequence"]),
                               "motif_positions": str(find_motif(r["sequence"], motif) if motif else ""),
                               "RNA": transcribe(r["sequence"]), "protein": translate(r["sequence"])}
                              for r in good])
        if page == "Charts":
            st.subheader("Nucleotide composition")
            st.bar_chart(table[list("ATGC")].sum())
            for title, col in [("GC content (%)", "GC%"), ("AT content (%)", "AT%"), ("Sequence length", "length")]:
                st.subheader(title)
                st.bar_chart(table.set_index("id")[col])
        if page == "Download":
            st.download_button("Download CSV", table.to_csv(index=False), "results.csv")
    if page == "Download":
        st.download_button("Download TXT report", report, "report.txt")
        page_html = ("<meta charset='utf-8'><h1>DNA Analysis Report</h1>"
                     f"<pre style='white-space:pre-wrap'>{html.escape(report)}</pre>")
        if good:
            charts = [("Nucleotide composition", table[list("ATGC")].sum()),
                      ("GC content (%)", table.set_index("id")["GC%"]),
                      ("AT content (%)", table.set_index("id")["AT%"]),
                      ("Sequence length", table.set_index("id")["length"])]
            for title, data in charts:
                page_html += f"<h3>{title}</h3>"
                for label, v in data.items():
                    page_html += (f"<div>{html.escape(str(label))}: {v}<div style='background:#2f5d8c;height:14px;"
                                  f"width:{v / max(data.max(), 1) * 60}%;-webkit-print-color-adjust:exact'></div></div>")
        st.download_button("Download full report with graphs", page_html, "report.html", "text/html")
