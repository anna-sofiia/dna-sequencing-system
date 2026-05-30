"""
Модуль 2: Контроль якості та фільтрація рідів
Інформаційна система підтримки секвенування ДНК
Студентка: Анна-Софія Паук, ПМ-41
"""

import os
from collections import Counter
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction


# ─────────────────────────────────────────
#  ФІЛЬТРАЦІЯ РІДІВ
# ─────────────────────────────────────────

def filter_reads(reads, min_quality=20, min_length=50, max_n_percent=10):
    passed = []
    failed = {
        "low_quality": [],
        "too_short":   [],
        "too_many_n":  [],
    }

    for read in reads:
        seq  = str(read.seq).upper()
        qual = read.letter_annotations["phred_quality"]

        avg_qual  = sum(qual) / len(qual)
        n_percent = seq.count("N") / len(seq) * 100

        if avg_qual < min_quality:
            failed["low_quality"].append(read)
        elif len(seq) < min_length:
            failed["too_short"].append(read)
        elif n_percent > max_n_percent:
            failed["too_many_n"].append(read)
        else:
            passed.append(read)

    return passed, failed


def save_filtered_reads(reads, output_path):
    SeqIO.write(reads, output_path, "fastq")
    print(f"  Збережено: {output_path}")


# ─────────────────────────────────────────
#  СТАТИСТИКА ФІЛЬТРАЦІЇ
# ─────────────────────────────────────────

def filter_statistics(original, passed, failed):
    total = len(original)
    return {
        "total":          total,
        "passed":         len(passed),
        "passed_pct":     round(len(passed) / total * 100, 1),
        "low_quality":    len(failed["low_quality"]),
        "too_short":      len(failed["too_short"]),
        "too_many_n":     len(failed["too_many_n"]),
        "total_removed":  total - len(passed),
        "removed_pct":    round((total - len(passed)) / total * 100, 1),
    }


# ─────────────────────────────────────────
#  ДАНІ ДЛЯ JS-ДАШБОРДУ ФІЛЬТРАЦІЇ
# ─────────────────────────────────────────

def build_filter_dashboard(original_reads, passed_reads, stats):
    """
    Повертає словник з даними для інтерактивних графіків у браузері.
    Замінює plot_filter_results — PNG більше не створюється.
    """

    # ── Кругова діаграма ─────────────────────────────────────────
    pie_data = {
        "labels": [],
        "values": [],
        "colors": [],
    }
    pie_items = [
        ("Пройшли фільтр",      stats["passed"],       "#22c55e"),
        ("Низька якість (Q<20)", stats["low_quality"],  "#ef4444"),
        ("Занадто короткі",      stats["too_short"],    "#f59e0b"),
        ("Багато N",             stats["too_many_n"],   "#8b5cf6"),
    ]
    for label, value, color in pie_items:
        if value > 0:
            pie_data["labels"].append(label)
            pie_data["values"].append(value)
            pie_data["colors"].append(color)

    # ── Розподіл якості (гістограма) ─────────────────────────────
    # Семплюємо до 50k рідів щоб не передавати мегабайти в JSON
    MAX_SAMPLE = 50_000

    def sample_quals(reads, max_n):
        step = max(1, len(reads) // max_n)
        return [
            round(sum(r.letter_annotations["phred_quality"]) /
                  len(r.letter_annotations["phred_quality"]), 1)
            for r in reads[::step]
        ]

    before_quals = sample_quals(original_reads, MAX_SAMPLE)
    after_quals  = sample_quals(passed_reads,   MAX_SAMPLE)

    # Будуємо гістограму по бінах 0..40
    def to_hist(quals):
        c = Counter(round(q) for q in quals)
        return {
            "labels": list(range(0, 41)),
            "values": [c.get(i, 0) for i in range(0, 41)],
        }

    qual_before = to_hist(before_quals)
    qual_after  = to_hist(after_quals)

    # ── Розподіл довжин рідів ─────────────────────────────────────
    # Бінуємо довжини
    def lengths_hist(reads, max_n=MAX_SAMPLE):
        step = max(1, len(reads) // max_n)
        lens = [len(r.seq) for r in reads[::step]]
        if not lens:
            return {"labels": [], "values": []}
        min_l, max_l = min(lens), max(lens)
        bin_size = max(1, (max_l - min_l) // 40)
        bins = list(range(min_l, max_l + bin_size, bin_size))
        c = Counter()
        for l in lens:
            b = ((l - min_l) // bin_size) * bin_size + min_l
            c[b] += 1
        labels = [str(b) for b in bins]
        values = [c.get(b, 0) for b in bins]
        return {"labels": labels, "values": values}

    len_before = lengths_hist(original_reads)
    len_after  = lengths_hist(passed_reads)

    return {
        "pie":        pie_data,
        "qual_before": qual_before,
        "qual_after":  qual_after,
        "len_before":  len_before,
        "len_after":   len_after,
        "threshold":   20,
    }


# ─────────────────────────────────────────
#  ГОЛОВНА ФУНКЦІЯ
# ─────────────────────────────────────────

def run_quality_filter(reads, output_dir=".",
                min_quality=20, min_length=50, max_n_percent=10):
    print("\n" + "=" * 55)
    print("  МОДУЛЬ 2: Фільтрація якості рідів")
    print("=" * 55)
    print(f"\n  Параметри фільтрації:")
    print(f"  ├─ Мінімальна якість:  Q{min_quality}")
    print(f"  ├─ Мінімальна довжина: {min_length} bp")
    print(f"  └─ Максимум N:         {max_n_percent}%")

    print(f"\n[1/3] Фільтруємо {len(reads):,} рідів...")
    passed, failed = filter_reads(reads, min_quality, min_length, max_n_percent)
    stats = filter_statistics(reads, passed, failed)

    print(f"  Пройшли фільтр:  {stats['passed']:,} ({stats['passed_pct']}%)")
    print(f"  Відсіяно:        {stats['total_removed']:,} ({stats['removed_pct']}%)")
    print(f"  ├─ низька якість: {stats['low_quality']:,}")
    print(f"  ├─ занадто короткі: {stats['too_short']:,}")
    print(f"  └─ багато N:      {stats['too_many_n']:,}")

    print("\n[2/3] Зберігаємо відфільтровані ріди...")
    out_fastq = os.path.join(output_dir, "reads_filtered.fastq")
    save_filtered_reads(passed, out_fastq)

    print("\n[3/3] Формуємо дані для веб-дашборду...")
    dashboard = build_filter_dashboard(reads, passed, stats)

    print("\n" + "=" * 55)
    print("  Модуль 2 завершено успішно!")
    print("=" * 55)

    return passed, stats, dashboard