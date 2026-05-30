"""
Парсинг та базова статистика ДНК-послідовностей
Інформаційна система підтримки секвенування ДНК
Студентка: Анна-Софія Паук, ПМ-41
"""

import os
import tkinter as tk
from tkinter import filedialog
import matplotlib.pyplot as plt
from Bio import SeqIO, Entrez
from Bio.SeqUtils import gc_fraction


# ─────────────────────────────────────────
#  ВИБІР ФАЙЛІВ
# ─────────────────────────────────────────

def select_file(title, filetypes):

    root = tk.Tk()

    root.attributes('-topmost', True)

    root.withdraw()

    path = filedialog.askopenfilename(
        parent=root,
        title=title,
        filetypes=filetypes
    )

    root.destroy()

    return path

def select_output_dir():

    root = tk.Tk()

    root.attributes('-topmost', True)

    root.withdraw()

    path = filedialog.askdirectory(
        parent=root,
        title="Оберіть папку для збереження результатів"
    )

    root.destroy()

    return path

# ─────────────────────────────────────────
#  ПАРСИНГ
# ─────────────────────────────────────────

def parse_fasta(filepath):
    records = list(SeqIO.parse(filepath, "fasta"))
    print(f"  Зчитано послідовностей: {len(records)}")
    return records

def parse_fastq(filepath, max_reads=None):
    reads = []
    for i, record in enumerate(SeqIO.parse(filepath, "fastq")):
        reads.append(record)
        if max_reads and i + 1 >= max_reads:
            break
    print(f"  Зчитано рідів: {len(reads):,}")
    return reads

def fetch_reference_from_ncbi(accession, email, output_path=None):
    Entrez.email = email
    print(f"  Завантажуємо {accession} з NCBI...")
    handle = Entrez.efetch(
        db="nucleotide", id=accession,
        rettype="fasta", retmode="text"
    )
    record = SeqIO.read(handle, "fasta")
    handle.close()
    if output_path:
        SeqIO.write(record, output_path, "fasta")
        print(f"  Збережено у: {output_path}")
    return record


# ─────────────────────────────────────────
#  СТАТИСТИКА
# ─────────────────────────────────────────

def get_gc_content(seq):
    return round(gc_fraction(seq) * 100, 2)

def get_nucleotide_frequencies(seq):
    seq = str(seq).upper()
    total = len(seq)
    return {
        "A": round(seq.count("A") / total * 100, 2),
        "T": round(seq.count("T") / total * 100, 2),
        "G": round(seq.count("G") / total * 100, 2),
        "C": round(seq.count("C") / total * 100, 2),
    }

def fastq_statistics(reads):
    if not reads:
        return {}
    lengths   = [len(r.seq) for r in reads]
    avg_quals = [
        round(sum(r.letter_annotations["phred_quality"]) /
              len(r.letter_annotations["phred_quality"]), 2)
        for r in reads
    ]
    gc_values   = [get_gc_content(r.seq) for r in reads]
    low_quality = sum(1 for q in avg_quals if q < 20)
    return {
        "total_reads":       len(reads),
        "avg_length":        round(sum(lengths) / len(lengths), 1),
        "min_length":        min(lengths),
        "max_length":        max(lengths),
        "avg_quality":       round(sum(avg_quals) / len(avg_quals), 2),
        "low_quality_reads": low_quality,
        "low_quality_pct":   round(low_quality / len(reads) * 100, 1),
        "avg_gc":            round(sum(gc_values) / len(gc_values), 2),
        "gc_values":         gc_values,
        "qualities":         avg_quals,
        "lengths":           lengths,
    }


# ─────────────────────────────────────────
#  ВІЗУАЛІЗАЦІЯ
# ─────────────────────────────────────────

def plot_statistics(fasta_records, fastq_stats, output_dir="."):
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(
        "Статистика вхідних даних — Mycoplasmoides genitalium",
        fontsize=15, fontweight="bold"
    )
    colors = ["#4C9BE8", "#E8744C", "#4CE896", "#E8C74C"]

    ax1 = axes[0, 0]
    if fasta_records:
        seq   = fasta_records[0].seq
        freqs = get_nucleotide_frequencies(seq)
        nucs  = ["A", "T", "G", "C"]
        vals  = [freqs[n] for n in nucs]
        bars  = ax1.bar(nucs, vals, color=colors, width=0.5,
                        edgecolor="white", linewidth=1.2)
        ax1.set_title("Нуклеотидний склад референсу", fontweight="bold")
        ax1.set_ylabel("Частота (%)")
        ax1.set_ylim(0, max(vals) * 1.25)
        for bar, val in zip(bars, vals):
            ax1.text(bar.get_x() + bar.get_width()/2,
                     bar.get_height() + 0.3,
                     f"{val}%", ha="center", va="bottom", fontsize=10)
        ax1.text(0.98, 0.95, f"GC-склад: {get_gc_content(seq)}%",
                 transform=ax1.transAxes, ha="right", va="top", fontsize=10,
                 bbox=dict(boxstyle="round,pad=0.3",
                           facecolor="#f0f0f0", alpha=0.8))

    ax2 = axes[0, 1]
    if fastq_stats:
        ax2.hist(fastq_stats["gc_values"], bins=40, color="#4C9BE8",
                 edgecolor="white", linewidth=0.5, alpha=0.85)
        ax2.axvline(fastq_stats["avg_gc"], color="#E8444C", linewidth=2,
                    linestyle="--",
                    label=f'Середнє: {fastq_stats["avg_gc"]}%')
        ax2.set_title("Розподіл GC-складу рідів", fontweight="bold")
        ax2.set_xlabel("GC-склад (%)")
        ax2.set_ylabel("Кількість рідів")
        ax2.legend(fontsize=9)

    ax3 = axes[1, 0]
    if fastq_stats:
        ax3.hist(fastq_stats["qualities"], bins=40, color="#4CE896",
                 edgecolor="white", linewidth=0.5, alpha=0.85)
        ax3.axvline(20, color="#E8444C", linewidth=2,
                    linestyle="--", label="Поріг Q20")
        ax3.axvline(fastq_stats["avg_quality"], color="#333",
                    linewidth=2, linestyle="-",
                    label=f'Середнє: Q{fastq_stats["avg_quality"]}')
        ax3.set_title("Розподіл середньої якості рідів", fontweight="bold")
        ax3.set_xlabel("Phred score (Q)")
        ax3.set_ylabel("Кількість рідів")
        ax3.legend(fontsize=9)

    ax4 = axes[1, 1]
    ax4.axis("off")
    if fastq_stats and fasta_records:
        ref  = fasta_records[0]
        rows = [
            ["── РЕФЕРЕНС ──",       ""],
            ["Accession",            ref.id],
            ["Довжина геному",       f"{len(ref.seq):,} bp"],
            ["GC-склад геному",      f"{get_gc_content(ref.seq)}%"],
            ["── РІДИ (FASTQ) ──",   ""],
            ["Кількість рідів",      f"{fastq_stats['total_reads']:,}"],
            ["Середня довжина",      f"{fastq_stats['avg_length']} bp"],
            ["Середня якість",       f"Q{fastq_stats['avg_quality']}"],
            ["Низькоякісних (Q<20)", f"{fastq_stats['low_quality_reads']} "
                                     f"({fastq_stats['low_quality_pct']}%)"],
            ["Середній GC рідів",    f"{fastq_stats['avg_gc']}%"],
        ]
        table = ax4.table(cellText=rows,
                          colLabels=["Параметр", "Значення"],
                          loc="center", cellLoc="left")
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1.2, 1.65)
        for j in range(2):
            table[0, j].set_facecolor("#4C9BE8")
            table[0, j].set_text_props(color="white", fontweight="bold")
        for i in [1, 5]:
            for j in range(2):
                table[i, j].set_facecolor("#f0f4ff")
                table[i, j].set_text_props(fontweight="bold", color="#444")
        ax4.set_title("Зведена статистика", fontweight="bold")

    plt.tight_layout()
    out_path = os.path.join(output_dir, "parser_statistics.png")
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Графік збережено: {out_path}")
    return out_path


# ─────────────────────────────────────────
#  ГОЛОВНА ФУНКЦІЯ
# ─────────────────────────────────────────

def run_parser(output_dir=None):
    print("=" * 55)
    print("  ПАРСИНГ ТА СТАТИСТИКА")
    print("=" * 55)

    print("\n  Оберіть вхідні файли у діалогових вікнах...")

    fasta_path = select_file(
        title="Оберіть референсний геном (FASTA)",
        filetypes=[("FASTA файли", "*.fasta *.fa *.fna"), ("Всі файли", "*.*")]
    )
    if not fasta_path:
        print("  FASTA файл не обрано.")
        return None, None, None

    fastq_path = select_file(
        title="Оберіть файл рідів (FASTQ)",
        filetypes=[("FASTQ файли", "*.fastq *.fq"), ("Всі файли", "*.*")]
    )
    if not fastq_path:
        print("  FASTQ файл не обрано.")
        return None, None, None

    if output_dir is None:
        output_dir = select_output_dir() or os.path.dirname(fasta_path)

    os.makedirs(output_dir, exist_ok=True)

    print("\n[1/3] Зчитуємо референсний геном...")
    fasta_records = parse_fasta(fasta_path)
    ref = fasta_records[0]
    print(f"  ID: {ref.id}")
    print(f"  Довжина: {len(ref.seq):,} bp")
    print(f"  GC-склад: {get_gc_content(ref.seq)}%")

    print("\n[2/3] Зчитуємо ріди...")
    reads = parse_fastq(fastq_path, max_reads=None)
    stats = fastq_statistics(reads)
    print(f"  Середня довжина: {stats['avg_length']} bp")
    print(f"  Середня якість: Q{stats['avg_quality']}")
    print(f"  Низькоякісних (Q<20): "
          f"{stats['low_quality_reads']} ({stats['low_quality_pct']}%)")
    print(f"  Середній GC-склад: {stats['avg_gc']}%")

    print("\n[3/3] Будуємо графіки...")
    plot_statistics(fasta_records, stats, output_dir)

    print("\n" + "=" * 55)
    print("  Парсинг завершено успішно!")
    print("=" * 55)

    return fasta_records, reads, stats