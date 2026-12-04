import streamlit as st

# Standard genetic code: build a codon -> 1-letter code table
bases = "TCAG"
amino = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
codons = [a + b + c for a in bases for b in bases for c in bases]
codon_table = dict(zip(codons, amino))

# Map 1-letter amino acid code -> full name
full_names = {
    "A": "Alanine",
    "R": "Arginine",
    "N": "Asparagine",
    "D": "Aspartic acid",
    "C": "Cysteine",
    "E": "Glutamic acid",
    "Q": "Glutamine",
    "G": "Glycine",
    "H": "Histidine",
    "I": "Isoleucine",
    "L": "Leucine",
    "K": "Lysine",
    "M": "Methionine",
    "F": "Phenylalanine",
    "P": "Proline",
    "S": "Serine",
    "T": "Threonine",
    "W": "Tryptophan",
    "Y": "Tyrosine",
    "V": "Valine",
    "*": "Stop codon",
}


def parse_fasta_text(raw_text):
    """Return (header, clean_sequence) from FASTA text or plain sequence text."""
    lines = [line.strip() for line in raw_text.splitlines() if line.strip()]
    header = "Pasted / Raw Sequence"
    seq_parts = []

    for line in lines:
        if line.startswith(">"):
            header = line[1:].strip() or "Unnamed FASTA Sequence"
        else:
            seq_parts.append(line)

    clean_seq = "".join(seq_parts).upper().replace(" ", "")
    return header, clean_seq


def get_reverse_complement(seq):
    """Return the reverse complement of a DNA sequence."""
    complement = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(complement[base] for base in reversed(seq))


def translate_frame(seq, frame):
    """Translate DNA from a given reading frame (0, 1, or 2) until first stop codon."""
    protein_names = []
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = codon_table[codon]
        if aa == "*":
            break
        protein_names.append(full_names[aa])

    if protein_names:
        return " - ".join(protein_names)
    return "None (no full codon or immediate stop codon)"


st.title("DNA Sequence Analyzer")

uploaded_file = st.file_uploader(
    "Upload a FASTA file (optional):",
    type=["fasta", "fa", "txt"],
)

pasted_seq = st.text_input("Or paste a DNA sequence:")

seq_label = ""
seq = ""

if uploaded_file is not None:
    raw_content = uploaded_file.getvalue().decode("utf-8", errors="replace")
    seq_label, seq = parse_fasta_text(raw_content)
elif pasted_seq.strip():
    seq_label, seq = parse_fasta_text(pasted_seq)

if seq:
    st.write("Sequence source:", seq_label)

    if any(base not in "ATGC" for base in seq):
        st.error("Invalid sequence: use only A, T, G, C.")
    else:
        length = len(seq)
        a_count = seq.count("A")
        t_count = seq.count("T")
        g_count = seq.count("G")
        c_count = seq.count("C")

        st.write("Length:", length)
        st.write("A:", a_count)
        st.write("T:", t_count)
        st.write("G:", g_count)
        st.write("C:", c_count)

        gc = (g_count + c_count) / length * 100
        st.write("GC content:", round(gc, 2), "%")

        rev_comp = get_reverse_complement(seq)
        st.write("Reverse complement:", rev_comp)

        # DNA -> RNA (T becomes U)
        rna = seq.replace("T", "U")
        st.write("RNA:", rna)

        # Forward strand reading frames (0, 1, 2)
        fwd_frame_0 = translate_frame(seq, 0)
        fwd_frame_1 = translate_frame(seq, 1)
        fwd_frame_2 = translate_frame(seq, 2)

        st.subheader("Forward Strand Proteins (5' to 3')")
        st.write("Frame 0:", fwd_frame_0)
        st.write("Frame 1:", fwd_frame_1)
        st.write("Frame 2:", fwd_frame_2)

        # Reverse complement strand reading frames (0, 1, 2)
        rc_frame_0 = translate_frame(rev_comp, 0)
        rc_frame_1 = translate_frame(rev_comp, 1)
        rc_frame_2 = translate_frame(rev_comp, 2)

        st.subheader("Reverse Complement Proteins (5' to 3')")
        st.write("Rev-Comp Frame 0:", rc_frame_0)
        st.write("Rev-Comp Frame 1:", rc_frame_1)
        st.write("Rev-Comp Frame 2:", rc_frame_2)

        # Build text report for download
        report = (
            f"Sequence Source: {seq_label}\n"
            f"DNA Sequence: {seq}\n"
            f"Length: {length}\n"
            f"A: {a_count}\n"
            f"T: {t_count}\n"
            f"G: {g_count}\n"
            f"C: {c_count}\n"
            f"GC content: {round(gc, 2)}%\n"
            f"Reverse complement: {rev_comp}\n"
            f"RNA: {rna}\n"
            f"Forward Frame 0 Protein: {fwd_frame_0}\n"
            f"Forward Frame 1 Protein: {fwd_frame_1}\n"
            f"Forward Frame 2 Protein: {fwd_frame_2}\n"
            f"Reverse Complement Frame 0 Protein: {rc_frame_0}\n"
            f"Reverse Complement Frame 1 Protein: {rc_frame_1}\n"
            f"Reverse Complement Frame 2 Protein: {rc_frame_2}\n"
        )

        st.download_button(
            label="Download Results (.txt)",
            data=report,
            file_name="dna_analysis_results.txt",
            mime="text/plain",
        )
