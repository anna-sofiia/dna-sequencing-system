import os
import csv
import json
from collections import defaultdict

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

from Bio.Align import PairwiseAligner


# ДОПОМІЖНІ ФУНКЦІЇ

def reverse_complement(seq):
    comp = str.maketrans("ATGCN", "TACGN")
    return str(seq).upper().translate(comp)[::-1]


def detect_comparison_mode(query_records):
    if len(query_records) == 1 and len(query_records[0]) > 10_000:
        return 'genome'
    return 'contigs'

def detect_sequence_type(seq):
    seq = seq.upper()
    if len(seq) > 100_000:
        return 'genome'
    if len(seq) > 500:
        return 'contig'
    return 'short'


def _make_aligner():
    """Створює налаштований PairwiseAligner для ДНК."""
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 1
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5
    return aligner


# БЛОЧНЕ ВИРІВНЮВАННЯ

_CHUNK   = 1000
_OVERLAP = 150


def align_genome2_to_genome1(genome1, genome2):

    genome1 = str(genome1).upper()
    genome2 = str(genome2).upper()

    aligner       = _make_aligner()
    aligned_chars = ['N'] * len(genome1)
    anchors       = []

    DOT_STEP = 10  # кожен 10-й чанк → anchor для dot-plot

    for chunk_idx, i in enumerate(range(0, len(genome1), _CHUNK)):
        r_chunk = genome1[i:i + _CHUNK + _OVERLAP]
        q_chunk = genome2[i:i + _CHUNK + _OVERLAP]

        if not r_chunk or not q_chunk:
            break

        aln = aligner.align(r_chunk, q_chunk)[0]
        ar, aq = aln[0], aln[1]

        ref_pos = i
        q_pos   = i  # приблизна позиція у genome2 для dot-plot

        for a, b in zip(ar, aq):
            if a != '-':
                ref_pos += 1

            rp = ref_pos - 1  # індекс у genome1
            if rp >= i + _CHUNK:
                break  # виходимо за межі цього чанку

            if 0 <= rp < len(genome1):
                if b != '-':
                    aligned_chars[rp] = b
                    q_pos += 1
                else:
                    aligned_chars[rp] = '-'

        # Anchor-точки для dot-plot (рідкіше щоб не перевантажувати графік)
        if chunk_idx % DOT_STEP == 0:
            anchors.append((i, i))

    aligned_str = ''.join(aligned_chars)
    covered     = sum(1 for c in aligned_str if c not in ('N', '-'))
    print(f"  Chunked вирівнювання: покрито {covered / len(genome1) * 100:.2f}% геному")

    return aligned_str, anchors


# ГЕНОМ vs ГЕНОМ

def compare_genomes_window(genome1, genome2, window_size=1000):
    genome1 = str(genome1).upper()
    genome2 = str(genome2).upper()

    print("  Будуємо chunked вирівнювання...")
    genome2_aligned, anchors = align_genome2_to_genome1(genome1, genome2)

    snps           = []
    coverage       = []
    total_matches  = 0
    total_compared = 0
    window_sims    = []
    positions      = []

    for win_start in range(0, len(genome1), window_size):
        win_end = min(win_start + window_size, len(genome1))
        seg1    = genome1[win_start:win_end]
        seg2    = genome2_aligned[win_start:win_end]

        win_matches  = 0
        win_compared = 0

        for i, (a, b) in enumerate(zip(seg1, seg2)):
            pos = win_start + i

            if b in ('N', '-'):
                coverage.append(0)
                continue

            coverage.append(1)
            win_compared += 1

            if a == b:
                win_matches += 1
            else:
                snps.append({
                    "position":  pos,
                    "reference": a,
                    "consensus": b,
                    "type":      "SNP",
                })

        total_matches  += win_matches
        total_compared += win_compared

        sim = round(win_matches / win_compared * 100, 2) if win_compared else 0.0
        window_sims.append(sim)
        positions.append(win_start)

    overall_sim  = round(total_matches / total_compared * 100, 2) if total_compared else 0.0
    covered      = sum(coverage)
    coverage_pct = round(covered / len(genome1) * 100, 2)

    print(f"  SNP знайдено: {len(snps):,}")
    print(f"  Схожість: {overall_sim}%")
    print(f"  Покриття: {coverage_pct}%")

    return snps, coverage, overall_sim, window_sims, positions, coverage_pct, anchors


# PAIRWISE COMPARE

def pairwise_compare(seq1, seq2, id1="seq1", id2="seq2"):
    seq1 = str(seq1).upper()
    seq2 = str(seq2).upper()

    if not seq1 or not seq2:
        raise ValueError("Обидві послідовності мають бути непорожніми.")

    seq_type1 = detect_sequence_type(seq1)
    seq_type2 = detect_sequence_type(seq2)

    # Референс — довший рядок
    if len(seq2) > len(seq1):
        seq1, seq2 = seq2, seq1
        id1, id2   = id2, id1
        seq_type1, seq_type2 = seq_type2, seq_type1

    aligner = _make_aligner()
    snps    = []
    matches = 0
    compared = 0

    for i in range(0, len(seq1), _CHUNK):
        r = seq1[i:i + _CHUNK + _OVERLAP]
        q = seq2[i:i + _CHUNK + _OVERLAP]
        if not q:
            # Хвіст seq1 без пари — все делеції, не рахуємо як SNP
            break

        aln = aligner.align(r, q)[0]
        ar, aq = aln[0], aln[1]
        ref_pos = i

        for a, b in zip(ar, aq):
            if a != '-':
                ref_pos += 1
            if ref_pos > i + _CHUNK:
                break
            if a == '-' or b == '-':
                continue  # gap — не рахуємо у similarity
            compared += 1
            if a == b:
                matches += 1
            else:
                snps.append({
                    "position":  ref_pos - 1,
                    "reference": a,
                    "consensus": b,
                    "type":      "SNP",
                })

    similarity   = round(matches / compared * 100, 2) if compared else 0.0
    coverage_pct = round(compared / len(seq1) * 100, 2)

    return {
        "similarity":   similarity,
        "num_snps":     len(snps),
        "coverage_pct": coverage_pct,
        "snps":         snps[:1000],
        "seq_type1":    seq_type1,
        "seq_type2":    seq_type2,
        "length1":      len(seq1),
        "length2":      len(seq2),
    }


# КОНТИГИ vs РЕФЕРЕНС
def find_best_position(contig, reference):
    """Vote-based пошук позиції контигу в референсі."""
    contig    = str(contig).upper()
    reference = str(reference).upper()
    contig_rc = reverse_complement(contig)

    def vote(seq):
        votes     = {}
        probe_len = 40
        step      = 100
        for s in range(0, max(1, len(seq) - probe_len), step):
            probe = seq[s:s + probe_len]
            pos   = reference.find(probe)
            if pos >= 0:
                implied = pos - s
                votes[implied] = votes.get(implied, 0) + 1
        return votes

    votes_fwd = vote(contig)
    votes_rev = vote(contig_rc)

    if not votes_fwd and not votes_rev:
        return -1, False

    best_fwd = max(votes_fwd.items(), key=lambda x: x[1]) if votes_fwd else (0, 0)
    best_rev = max(votes_rev.items(), key=lambda x: x[1]) if votes_rev else (0, 0)

    if best_rev[1] > best_fwd[1]:
        return max(0, best_rev[0]), True
    return max(0, best_fwd[0]), False


def build_coverage(contigs, reference):
    coverage       = [0] * len(reference)
    mapped_contigs = []

    for contig in contigs:
        pos, is_reverse = find_best_position(contig, reference)
        if pos == -1 or pos >= len(reference):
            continue
        seq = str(contig).upper()
        if is_reverse:
            seq = reverse_complement(seq)
        mapped_contigs.append((seq, pos))
        for i in range(len(seq)):
            gp = pos + i
            if 0 <= gp < len(reference):
                coverage[gp] += 1

    return coverage, mapped_contigs


def build_consensus(reference_length, mapped_contigs):
    position_votes = defaultdict(list)
    for contig, pos in mapped_contigs:
        for i, nucleotide in enumerate(contig):
            gp = pos + i
            position_votes[gp].append(nucleotide)
    consensus = []
    for i in range(reference_length):
        if i not in position_votes:
            consensus.append("N")
        else:
            nucs = position_votes[i]
            consensus.append(max(set(nucs), key=nucs.count))
    return "".join(consensus)


def find_snps(consensus, reference):
    snps = []
    for i, (a, b) in enumerate(zip(consensus, reference)):
        if a == "N":
            continue
        if a != b:
            snps.append({
                "position":  i,
                "reference": b,
                "consensus": a,
                "type":      "SNP",
            })
    return snps


def calculate_similarity(consensus, reference):
    matches  = 0
    compared = 0
    for a, b in zip(consensus, reference):
        if a == "N":
            continue
        compared += 1
        if a == b:
            matches += 1
    return round(matches / compared * 100, 2) if compared else 0

# ГРАФІКИ

def plot_coverage(coverage, output_dir="."):
    plt.figure(figsize=(16, 4))
    step = max(1, len(coverage) // 2000)
    x    = list(range(0, len(coverage), step))
    y    = coverage[::step]
    plt.fill_between(x, y, color="#4C9BE8", alpha=0.6)
    plt.plot(x, y, color="#4C9BE8", linewidth=0.5)
    plt.title("Покриття геному (Genome Coverage)", fontweight="bold")
    plt.xlabel("Позиція в референсному геномі (bp)")
    plt.ylabel("Покриття")
    plt.tight_layout()
    out = os.path.join(output_dir, "coverage_plot.png")
    plt.savefig(out, dpi=150)
    plt.close()
    return out


def plot_similarity_windows(window_similarities, positions, output_dir="."):
    plt.figure(figsize=(16, 4))
    plt.plot(positions, window_similarities, color="#4CE896", linewidth=1)
    plt.fill_between(positions, window_similarities, color="#4CE896", alpha=0.3)
    avg = sum(window_similarities) / len(window_similarities) if window_similarities else 0
    plt.axhline(avg, color="#E8444C", linewidth=1.5,
                linestyle="--", label=f"Середня: {avg:.2f}%")
    plt.title("Схожість по геному (вікна 1000 bp)", fontweight="bold")
    plt.xlabel("Позиція в геномі (bp)")
    plt.ylabel("Схожість (%)")
    plt.ylim(0, 100)
    plt.legend(fontsize=9)
    plt.tight_layout()
    out = os.path.join(output_dir, "similarity_plot.png")
    plt.savefig(out, dpi=150)
    plt.close()
    return out


def plot_snp_distribution(snps, genome_length, output_dir="."):
    plt.figure(figsize=(16, 4))
    if snps:
        pos_list = [s["position"] for s in snps]
        plt.hist(pos_list, bins=200, color="#E8744C",
                 edgecolor="none", alpha=0.85)
    plt.title("Розподіл мутацій по геному", fontweight="bold")
    plt.xlabel("Позиція в геномі (bp)")
    plt.ylabel("Кількість SNP")
    plt.xlim(0, genome_length)
    plt.tight_layout()
    out = os.path.join(output_dir, "snp_distribution.png")
    plt.savefig(out, dpi=150)
    plt.close()
    return out


def plot_dotplot(anchors, genome_length, output_dir="."):
    if not anchors:
        return None
    xs = [a[0] for a in anchors]
    ys = [a[1] for a in anchors]
    fig, ax = plt.subplots(figsize=(8, 8))
    ax.plot([0, genome_length], [0, genome_length],
            color="#cccccc", linewidth=1, linestyle="--",
            label="Ідеальна діагональ", zorder=1)
    ax.scatter(xs, ys, s=4, alpha=0.6, color="#378ADD",
               linewidths=0, zorder=2)
    gl_kb  = genome_length / 1000
    ticks  = [int(i * gl_kb / 5) * 1000 for i in range(6)]
    labels = [f"{t // 1000}k" for t in ticks]
    ax.set_xticks(ticks); ax.set_xticklabels(labels)
    ax.set_yticks(ticks); ax.set_yticklabels(labels)
    ax.set_xlim(0, genome_length); ax.set_ylim(0, genome_length)
    ax.set_xlabel("G37 (референс)", fontsize=11)
    ax.set_ylabel("J10P40 (зразок)", fontsize=11)
    ax.set_title("Dot-plot вирівнювання геномів", fontweight="bold", fontsize=13)
    ax.legend(fontsize=9); ax.set_aspect('equal')
    plt.tight_layout()
    out = os.path.join(output_dir, "dotplot.png")
    plt.savefig(out, dpi=150)
    plt.close()
    return out


def plot_summary(snps, window_similarities, positions,
                 anchors, genome_length, output_dir="."):
    fig = plt.figure(figsize=(18, 14))
    gs  = gridspec.GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)

    ax1 = fig.add_subplot(gs[:, 0])
    if anchors:
        xs = [a[0] for a in anchors]
        ys = [a[1] for a in anchors]
        ax1.plot([0, genome_length], [0, genome_length],
                 color="#cccccc", lw=1, ls="--", label="Ідеальна діагональ")
        ax1.scatter(xs, ys, s=3, alpha=0.5, color="#378ADD",
                    linewidths=0, label="Anchor-точки")
        ticks  = [int(i * genome_length / 5 / 1000) * 1000 for i in range(6)]
        labels = [f"{t // 1000}k" for t in ticks]
        ax1.set_xticks(ticks); ax1.set_xticklabels(labels)
        ax1.set_yticks(ticks); ax1.set_yticklabels(labels)
        ax1.set_xlim(0, genome_length); ax1.set_ylim(0, genome_length)
        ax1.set_aspect('equal'); ax1.legend(fontsize=8)
    ax1.set_xlabel("G37 (референс, bp)", fontsize=10)
    ax1.set_ylabel("J10P40 (зразок, bp)", fontsize=10)
    ax1.set_title("Dot-plot вирівнювання", fontweight="bold")

    ax2 = fig.add_subplot(gs[0, 1])
    if snps:
        pos_list = [s["position"] for s in snps]
        ax2.hist(pos_list, bins=150, color="#E8744C", edgecolor="none", alpha=0.85)
    ax2.set_xlim(0, genome_length)
    ax2.set_xlabel("Позиція (bp)", fontsize=10)
    ax2.set_ylabel("SNP / вікно", fontsize=10)
    ax2.set_title("Розподіл SNP мутацій", fontweight="bold")
    xt = [int(i * genome_length / 4 / 1000) * 1000 for i in range(5)]
    ax2.set_xticks(xt); ax2.set_xticklabels([f"{t // 1000}k" for t in xt])

    ax3 = fig.add_subplot(gs[1, 1])
    if window_similarities:
        ax3.plot(positions, window_similarities, color="#4CE896", linewidth=1)
        ax3.fill_between(positions, window_similarities, color="#4CE896", alpha=0.3)
        avg = sum(window_similarities) / len(window_similarities)
        ax3.axhline(avg, color="#E8444C", linewidth=1.5,
                    linestyle="--", label=f"Середня: {avg:.2f}%")
        ax3.legend(fontsize=8)
    ax3.set_ylim(0, 100); ax3.set_xlim(0, genome_length)
    ax3.set_xlabel("Позиція (bp)", fontsize=10)
    ax3.set_ylabel("Схожість (%)", fontsize=10)
    ax3.set_title("Схожість по геному (вікна 1000 bp)", fontweight="bold")
    ax3.set_xticks(xt); ax3.set_xticklabels([f"{t // 1000}k" for t in xt])

    plt.suptitle("Порівняння геномів: G37 vs J10P40",
                 fontsize=15, fontweight="bold", y=1.01)
    out = os.path.join(output_dir, "summary_plot.png")
    plt.savefig(out, dpi=150, bbox_inches="tight")
    plt.close()
    return out

# ЗБЕРЕЖЕННЯ

def save_consensus(consensus, output_dir="."):
    out = os.path.join(output_dir, "assembled_consensus.fasta")
    with open(out, "w") as f:
        f.write(">assembled_consensus\n")
        for i in range(0, len(consensus), 70):
            f.write(consensus[i:i + 70] + "\n")
    return out


def save_snps(snps, output_dir="."):
    out = os.path.join(output_dir, "snps.csv")
    with open(out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Position", "Reference", "Consensus", "Type"])
        for snp in snps:
            writer.writerow([
                snp["position"],
                snp["reference"],
                snp["consensus"],
                snp.get("type", "SNP"),
            ])
    return out


def save_anchors(anchors, output_dir="."):
    out = os.path.join(output_dir, "anchors.json")
    with open(out, "w") as f:
        json.dump(anchors, f)
    return out

def build_compare_dashboard(snps, coverage, win_sim, positions,
                             genome_length, mode="genome"):
    from collections import Counter

    # SNP breakdown донат
    transition_map = {
        frozenset({"A", "G"}): "A↔G (транзиція)",
        frozenset({"C", "T"}): "C↔T (транзиція)",
        frozenset({"A", "C"}): "A↔C (трансверсія)",
        frozenset({"A", "T"}): "A↔T (трансверсія)",
        frozenset({"G", "C"}): "G↔C (трансверсія)",
        frozenset({"G", "T"}): "G↔T (трансверсія)",
    }
    type_counter = Counter()
    for snp in snps:
        r = snp.get("reference", "?").upper()
        c = snp.get("consensus", "?").upper()
        key = frozenset({r, c})
        type_counter[transition_map.get(key, f"{r}→{c}")] += 1

    sorted_types = sorted(type_counter.items(), key=lambda x: -x[1])
    snp_breakdown = {
        "labels": [t[0] for t in sorted_types],
        "values": [t[1] for t in sorted_types],
        "colors": ["#3b82f6","#22c55e","#ef4444","#f59e0b","#8b5cf6","#14b8a6"][:len(sorted_types)],
    }

    # Лоліплот щільності
    bin_size = max(5000, genome_length // 100)
    num_bins = genome_length // bin_size + 1
    snp_bins = [0] * num_bins
    for snp in snps:
        idx = snp["position"] // bin_size
        if 0 <= idx < num_bins:
            snp_bins[idx] += 1

    lollipop_density = {
        "labels": [f"{round(i * bin_size / 1000)}k" for i in range(num_bins)],
        "values": snp_bins,
        "bin_size": bin_size,
    }

    # Bubble позиції SNP
    all_positions = sorted(s["position"] for s in snps)
    MAX_BUBBLE = 800
    if len(all_positions) > MAX_BUBBLE:
        step = len(all_positions) // MAX_BUBBLE
        bubble_positions = all_positions[::step]
    else:
        bubble_positions = all_positions

    return {
        "snp_breakdown":      snp_breakdown,
        "lollipop_density":   lollipop_density,
        "bubble_positions":   bubble_positions,
        "genome_length":      genome_length,
        "total_snps":         len(all_positions),
        "mode":               mode,
    }