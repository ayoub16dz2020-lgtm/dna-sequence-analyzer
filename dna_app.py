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

# Average residue molecular weights (Da) for translated amino acids
residue_weights = {
    "A": 71.08,
    "R": 156.19,
    "N": 114.10,
    "D": 115.09,
    "C": 103.14,
    "E": 129.12,
    "Q": 128.13,
    "G": 57.05,
    "H": 137.14,
    "I": 113.16,
    "L": 113.16,
    "K": 128.17,
    "M": 131.20,
    "F": 147.18,
    "P": 97.12,
    "S": 87.08,
    "T": 101.10,
    "W": 186.21,
    "Y": 163.17,
    "V": 99.13,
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
    aa_codes = []

    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = codon_table[codon]
        if aa == "*":
            break
        protein_names.append(full_names[aa])
        aa_codes.append(aa)

    if protein_names:
        return " - ".join(protein_names), aa_codes
    return "None (no full codon or immediate stop codon)", []


def analyze_protein_stats(aa_codes):
    """Return amino acid counts (sorted) and approximate molecular weight (Da)."""
    if not aa_codes:
        return {}, 0.0

    counts = {}
    mw = 18.02  # Add water molecule for N/C termini on a linear peptide chain
    for aa in aa_codes:
        label = f"{full_names[aa]} ({aa})"
        counts[label] = counts.get(label, 0) + 1
        mw += residue_weights.get(aa, 110.0)

    sorted_counts = dict(sorted(counts.items(), key=lambda item: (-item[1], item[0])))
    return sorted_counts, round(mw, 2)


def get_codon_breakdown(seq, frame):
    """Return a list of codon dictionaries for a reading frame."""
    rows = []
    codon_num = 1
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = codon_table[codon]
        if codon == "ATG":
            role = "Start / Methionine"
        elif aa == "*":
            role = "Stop codon"
        else:
            role = full_names[aa]

        rows.append({
            "Codon #": codon_num,
            "Start Pos (1-based)": i + 1,
            "Codon": codon,
            "Meaning": role,
        })
        codon_num += 1
    return rows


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

        # Base count bar chart
        st.subheader("Base Count Chart")
        base_chart_data = {
            "A": a_count,
            "T": t_count,
            "G": g_count,
            "C": c_count,
        }
        st.bar_chart(base_chart_data)

        gc = (g_count + c_count) / length * 100
        st.write("GC content:", round(gc, 2), "%")

        rev_comp = get_reverse_complement(seq)
        st.write("Reverse complement:", rev_comp)

        # DNA -> RNA (T becomes U)
        rna = seq.replace("T", "U")
        st.write("RNA:", rna)

        # Forward strand reading frames (0, 1, 2)
        fwd_frame_0, fwd_codes_0 = translate_frame(seq, 0)
        fwd_frame_1, fwd_codes_1 = translate_frame(seq, 1)
        fwd_frame_2, fwd_codes_2 = translate_frame(seq, 2)

        st.subheader("Forward Strand Proteins (5' to 3')")
        st.write("Frame 0:", fwd_frame_0)
        st.write("Frame 1:", fwd_frame_1)
        st.write("Frame 2:", fwd_frame_2)

        # Reverse complement strand reading frames (0, 1, 2)
        rc_frame_0, rc_codes_0 = translate_frame(rev_comp, 0)
        rc_frame_1, rc_codes_1 = translate_frame(rev_comp, 1)
        rc_frame_2, rc_codes_2 = translate_frame(rev_comp, 2)

        st.subheader("Reverse Complement Proteins (5' to 3')")
        st.write("Rev-Comp Frame 0:", rc_frame_0)
        st.write("Rev-Comp Frame 1:", rc_frame_1)
        st.write("Rev-Comp Frame 2:", rc_frame_2)

        # Frame selector for Amino Acid Counts, Molecular Weight, and Codon Breakdown
        st.subheader("Frame Details: Amino Acids, Molecular Weight & Codons")
        frame_choice = st.selectbox(
            "Choose a strand and reading frame to inspect:",
            [
                "Forward Frame 0",
                "Forward Frame 1",
                "Forward Frame 2",
                "Rev-Comp Frame 0",
                "Rev-Comp Frame 1",
                "Rev-Comp Frame 2",
            ],
        )

        frame_lookup = {
            "Forward Frame 0": (seq, 0, fwd_codes_0),
            "Forward Frame 1": (seq, 1, fwd_codes_1),
            "Forward Frame 2": (seq, 2, fwd_codes_2),
            "Rev-Comp Frame 0": (rev_comp, 0, rc_codes_0),
            "Rev-Comp Frame 1": (rev_comp, 1, rc_codes_1),
            "Rev-Comp Frame 2": (rev_comp, 2, rc_codes_2),
        }

        target_seq, frame_offset, selected_codes = frame_lookup[frame_choice]
        aa_counts, mol_weight = analyze_protein_stats(selected_codes)

        st.write("Translated amino acids before stop/end:", len(selected_codes))
        st.write("Approximate molecular weight:", mol_weight, "Da (", round(mol_weight / 1000, 3), "kDa)")

        if aa_counts:
            st.write("Amino acid counts:")
            for aa_label, count in aa_counts.items():
                st.write(f"- {aa_label}: {count}")
        else:
            st.write("Amino acid counts: None")

        codon_rows = get_codon_breakdown(target_seq, frame_offset)
        if codon_rows:
            st.write("Codon breakdown:")
            st.table(codon_rows)
        else:
            st.write("No complete 3-base codons in this frame.")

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
            f"Selected Frame ({frame_choice}) AA Count: {len(selected_codes)}\n"
            f"Selected Frame ({frame_choice}) Approx MW: {mol_weight} Da\n"
        )

        st.download_button(
            label="Download Results (.txt)",
            data=report,
            file_name="dna_analysis_results.txt",
            mime="text/plain",
        )
