import os
import sys
import uuid
import json
import threading
from pathlib import Path
from io import StringIO
import traceback

from django.conf import settings
from django.shortcuts import render
from django.http import JsonResponse
from django.views.decorators.http import require_POST
from Bio import SeqIO

from .forms import FastaUploadForm, FastqAssemblyForm

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(PROJECT_ROOT))

import matplotlib
matplotlib.use('Agg')

from quality_filter import filter_reads, filter_statistics, build_filter_dashboard
from de_bruijn import (build_de_bruijn_graph, assemble_contigs,
                       assembly_statistics, plot_assembly_results, save_contigs)
from parser import parse_fasta, fetch_reference_from_ncbi

from .forms import FastaUploadForm, FastqAssemblyForm, CompareForm
from alignment import (
    build_coverage, build_consensus,
    find_snps, calculate_similarity,
    plot_dotplot, plot_summary, save_anchors,
    save_snps, save_consensus,
    align_genome2_to_genome1,
    detect_comparison_mode,
    compare_genomes_window,
    pairwise_compare,
    detect_sequence_type,
build_compare_dashboard
)

# ─────────────────────────────────────────
# Статус задач
# ─────────────────────────────────────────

TASKS = {}


def set_status(task_id, step, message, progress,
               done=False, error=None, result=None):
    if task_id in TASKS:
        TASKS[task_id].update({
            "step": step, "message": message, "progress": progress,
            "done": done, "error": error, "result": result,
        })
    else:
        TASKS[task_id] = {
            "step": step, "message": message, "progress": progress,
            "done": done, "error": error, "result": result,
        }


# ─────────────────────────────────────────
# ФОНОВА ФУНКЦІЯ ЗБІРКИ
# ─────────────────────────────────────────

def run_assembly_task(task_id, fastq_path, result_dir,
                      min_quality, k_value, min_contig_length,
                      use_reference, reference_path):
    try:
        set_status(task_id, "parsing", "Читаємо FASTQ файл...", 5)
        reads = list(SeqIO.parse(fastq_path, "fastq"))
        if not reads:
            raise ValueError("FASTQ файл не містить рідів.")
        set_status(task_id, "parsing", f"Зчитано {len(reads):,} рідів", 15)

        set_status(task_id, "filtering",
                   f"Фільтруємо {len(reads):,} рідів за якістю Q{min_quality}...", 20)
        passed, failed = filter_reads(reads, min_quality=min_quality)
        stats = filter_statistics(reads, passed, failed)
        filter_dashboard = build_filter_dashboard(reads, passed, stats)
        set_status(task_id, "filtering",
                   f"Фільтрація: {stats['passed']:,} рідів пройшли ({stats['passed_pct']}%)", 35)

        set_status(task_id, "graph",
                   f"Будуємо граф де Брюйна (k={k_value})...", 40)
        # ← ЗМІНА 1: тепер повертає також kmer_counts
        graph, edge_count, kmer_counts = build_de_bruijn_graph(passed, k=k_value)
        if not graph:
            raise ValueError("Граф порожній — спробуйте зменшити k.")
        set_status(task_id, "graph",
                   f"Граф побудовано: {len(graph):,} вузлів", 60)

        set_status(task_id, "contigs", "Збираємо контиги...", 65)
        # ← ЗМІНА 2: тепер повертає також in_degree і out_degree
        contigs, in_degree, out_degree = assemble_contigs(
            graph, edge_count, min_contig_length=min_contig_length)
        if not contigs:
            raise ValueError("Контиги не сформовані — спробуйте зменшити параметри.")
        a_stats = assembly_statistics(contigs)
        save_contigs(contigs, result_dir)
        # ← ЗМІНА 3: передаємо нові дані для нових графіків
        a_dashboard = plot_assembly_results(
            contigs,
            a_stats,
            result_dir,
            kmer_counts=kmer_counts,
            edge_count=edge_count,
            in_degree=in_degree,
            out_degree=out_degree,
            graph=graph,
            min_count=max(1, int(k_value * 0.05)),
        )
        set_status(task_id, "contigs",
                   f"Зібрано {a_stats['num_contigs']:,} контигів, "
                   f"N50 = {a_stats['n50']:,} bp", 80)

        consensus_done   = False
        consensus_length = 0

        if use_reference and reference_path:
            set_status(task_id, "reference",
                       "Завантажуємо референс і будуємо консенсус...", 85)
            ref_records = parse_fasta(reference_path)
            reference   = str(ref_records[0].seq)
            coverage, mapped = build_coverage(contigs, reference)
            consensus        = build_consensus(len(reference), mapped)
            save_consensus(consensus, result_dir)
            consensus_done   = True
            consensus_length = len([c for c in consensus if c != "N"])
            set_status(task_id, "reference",
                       f"Консенсус побудовано: {consensus_length:,} bp покрито", 95)

        result_url = settings.MEDIA_URL + "results/" + task_id + "/"
        set_status(task_id, "done", "Збірку завершено!", 100, done=True,
                   result={
                       "total_reads":       len(reads),
                       "passed_reads":      stats["passed"],
                       "removed_reads":     stats["total_removed"],
                       "passed_pct":        stats["passed_pct"],
                       "num_contigs":       a_stats["num_contigs"],
                       "total_length":      a_stats["total_length"],
                       "max_contig":        a_stats["max_contig"],
                       "min_contig":        a_stats["min_contig"],
                       "avg_contig":        a_stats["avg_contig"],
                       "n50":               a_stats["n50"],
                       "filter_dashboard": filter_dashboard,
                       "contigs_url":       result_url + "contigs.fasta",
                       "consensus_done":    consensus_done,
                       "consensus_length":  consensus_length,
                       "assembly_dashboard": a_dashboard,
                       "consensus_url":     result_url + "assembled_consensus.fasta"
                                            if consensus_done else "",
                   })
    except Exception as e:
        traceback.print_exc()
        set_status(task_id, "error", str(e), 0, done=True, error=str(e))


# ─────────────────────────────────────────
# AJAX VIEWS — ЗБІРКА
# ─────────────────────────────────────────

@require_POST
def assemble_start(request):
    form = FastqAssemblyForm(request.POST, request.FILES)
    if not form.is_valid():
        return JsonResponse({"error": "Невірні дані форми."}, status=400)

    fastq_file = request.FILES.get("fastq_file")
    if not fastq_file or not fastq_file.name.lower().endswith((".fastq", ".fq")):
        return JsonResponse({"error": "Оберіть FASTQ файл (.fastq або .fq)"}, status=400)

    task_id    = str(uuid.uuid4())[:8]
    upload_dir = os.path.join(settings.MEDIA_ROOT, "uploads", task_id)
    result_dir = os.path.join(settings.MEDIA_ROOT, "results", task_id)
    os.makedirs(upload_dir, exist_ok=True)
    os.makedirs(result_dir, exist_ok=True)

    fastq_path = os.path.join(upload_dir, fastq_file.name)
    with open(fastq_path, "wb+") as f:
        for chunk in fastq_file.chunks():
            f.write(chunk)

    use_reference  = form.cleaned_data.get("use_reference", False)
    reference_path = None

    if use_reference:
        source = form.cleaned_data.get("reference_source", "file")
        if source == "file":
            ref_file = request.FILES.get("reference_file")
            if ref_file:
                reference_path = os.path.join(upload_dir, ref_file.name)
                with open(reference_path, "wb+") as f:
                    for chunk in ref_file.chunks():
                        f.write(chunk)
        elif source == "ncbi":
            accession = form.cleaned_data.get("ncbi_accession", "").strip()
            email     = form.cleaned_data.get("ncbi_email", "").strip()
            if accession and email:
                reference_path = os.path.join(upload_dir, f"{accession}.fasta")
                set_status(task_id, "ncbi",
                           f"Завантажуємо {accession} з NCBI...", 2)
                try:
                    fetch_reference_from_ncbi(accession, email, reference_path)
                except Exception as e:
                    return JsonResponse({"error": f"Помилка NCBI: {e}"}, status=400)

    set_status(task_id, "started", "Запускаємо обробку...", 0)
    threading.Thread(
        target=run_assembly_task,
        args=(task_id, fastq_path, result_dir,
              form.cleaned_data["min_quality"],
              form.cleaned_data["k_value"],
              form.cleaned_data["min_contig_length"],
              use_reference, reference_path),
        daemon=True,
    ).start()
    return JsonResponse({"task_id": task_id})


def assemble_status(request):
    task_id = request.GET.get("task_id")
    if not task_id or task_id not in TASKS:
        return JsonResponse({"error": "Задачу не знайдено."}, status=404)
    return JsonResponse(TASKS[task_id])


def assemble_result(request):
    task_id = request.GET.get("task_id")
    if not task_id or task_id not in TASKS:
        return JsonResponse({"error": "Задачу не знайдено."}, status=404)
    task = TASKS[task_id]
    if not task["done"]:
        return JsonResponse({"error": "Ще не готово."}, status=202)
    return JsonResponse(task)


# ─────────────────────────────────────────
# ЗВИЧАЙНІ VIEWS
# ─────────────────────────────────────────

def home(request):
    return render(request, 'webapp/home.html')

def about(request):
    return render(request, 'webapp/about.html')

def assemble(request):
    return render(request, 'webapp/assemble.html', {"form": FastqAssemblyForm()})


# ─────────────────────────────────────────
# FASTA VIEWER
# ─────────────────────────────────────────

def parse_fasta_content(uploaded_file):
    filename = uploaded_file.name.lower()
    if not filename.endswith((".fasta", ".fa", ".fna")):
        raise ValueError("Неправильний формат. Завантажте .fasta, .fa або .fna")
    content   = uploaded_file.read().decode("utf-8", errors="ignore")
    header    = ""
    seq_parts = []
    for line in content.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if not header:
                header = line
        else:
            seq_parts.append(line.upper())
    if not header:
        raise ValueError("Файл не містить FASTA-заголовка.")
    sequence = "".join(seq_parts)
    invalid  = set(sequence) - set("ATGCN")
    if invalid:
        raise ValueError("Файл містить невідомі символи: "
                         + ", ".join(sorted(invalid)))
    if not sequence:
        raise ValueError("Файл не містить послідовності.")
    return header, sequence


def calculate_gc_content(sequence):
    if not sequence:
        return 0
    return round((sequence.count("G") + sequence.count("C"))
                 / len(sequence) * 100, 2)

def calculate_sequence_dashboard(sequence, window_size=500):
    sequence = sequence.upper()
    length = len(sequence)

    composition = {
        "labels": ["A", "T", "G", "C", "N"],
        "values": [sequence.count(n) for n in "ATGCN"],
    }

    positions = []
    gc_values = []
    at_values = []

    for start in range(0, length, window_size):
        window = sequence[start:start + window_size]

        if not window:
            continue

        a = window.count("A")
        t = window.count("T")
        g = window.count("G")
        c = window.count("C")

        valid = a + t + g + c

        gc = round(((g + c) / valid) * 100, 2) if valid else 0
        at = round(((a + t) / valid) * 100, 2) if valid else 0

        positions.append(start + 1)
        gc_values.append(gc)
        at_values.append(at)

    codon_counts = {}
    bases = ["A", "T", "G", "C"]

    all_codons = [
        a + b + c
        for a in bases
        for b in bases
        for c in bases
    ]

    for codon in all_codons:
        codon_counts[codon] = 0

    coding_part = sequence[:len(sequence) - (len(sequence) % 3)]

    for i in range(0, len(coding_part), 3):
        codon = coding_part[i:i + 3]

        if len(codon) == 3 and set(codon) <= set("ATGC"):
            codon_counts[codon] += 1

    return {
        "composition": composition,

        "gc_at_content": {
            "labels": positions,
            "gc_values": gc_values,
            "at_values": at_values,
        },

        "codon_heatmap": [
            {
                "codon": codon,
                "count": codon_counts[codon],
            }
            for codon in all_codons
        ],
    }
def split_sequence_into_blocks(sequence, block_size=80):
    blocks = []
    for i in range(0, len(sequence), block_size):
        blocks.append({
            "start":    i + 1,
            "end":      min(i + block_size, len(sequence)),
            "sequence": sequence[i:i + block_size],
        })
    return blocks


def fasta_viewer(request):
    form = FastaUploadForm()
    context = {
        "form": form,
        "sequence_loaded": False,
        "error_message": None
    }

    if request.method == "POST":
        try:
            source_type = request.POST.get("source_type", "file")
            block_size = max(10, min(1000, int(request.POST.get("block_size", 80))))

            if source_type == "file":
                form = FastaUploadForm(request.POST, request.FILES)

                if not form.is_valid():
                    raise ValueError("Оберіть коректний FASTA-файл.")

                fasta_file = request.FILES.get("fasta_file")

                if not fasta_file:
                    raise ValueError("FASTA-файл не вибрано.")

                header, sequence = parse_fasta_content(fasta_file)

            elif source_type == "ncbi":
                accession = request.POST.get("ncbi_accession", "").strip()
                email = request.POST.get("ncbi_email", "").strip()

                if not accession:
                    raise ValueError("Введіть NCBI accession number.")

                if not email:
                    raise ValueError("Введіть email для запиту до NCBI.")

                temp_dir = os.path.join(settings.MEDIA_ROOT, "ncbi")
                os.makedirs(temp_dir, exist_ok=True)

                ncbi_path = os.path.join(temp_dir, f"{accession}.fasta")

                fetch_reference_from_ncbi(
                    accession,
                    email,
                    ncbi_path
                )

                with open(ncbi_path, "rb") as f:
                    class UploadedLikeFile:
                        name = f"{accession}.fasta"

                        def read(self_inner):
                            return f.read()

                    header, sequence = parse_fasta_content(UploadedLikeFile())

            else:
                raise ValueError("Невідомий тип джерела послідовності.")

            dashboard = calculate_sequence_dashboard(sequence)

            context = {
                "form": form,
                "sequence_loaded": True,
                "error_message": None,
                "header": header,
                "sequence_length": len(sequence),
                "gc_content": calculate_gc_content(sequence),
                "nucleotide_counts": {
                    n: sequence.count(n)
                    for n in "ATGCN"
                },
                "blocks": split_sequence_into_blocks(sequence, block_size),
                "block_size": block_size,
                "dashboard_json": json.dumps(dashboard),
            }

        except Exception as e:
            context = {
                "form": FastaUploadForm(),
                "sequence_loaded": False,
                "error_message": str(e)
            }

    return render(request, 'webapp/fasta_viewer.html', context)


# ─────────────────────────────────────────
# ФОНОВА ФУНКЦІЯ ПОРІВНЯННЯ
# ─────────────────────────────────────────

def run_compare_task(task_id, reference_path, query_path, result_dir):
    try:
        set_status(task_id, "parsing", "Читаємо FASTA файли...", 5)

        ref_records   = parse_fasta(reference_path)
        query_records = parse_fasta(query_path)
        reference     = str(ref_records[0].seq).upper()
        queries       = [str(r.seq).upper() for r in query_records]

        set_status(task_id, "parsing",
                   f"Референс: {len(reference):,} bp | "
                   f"Записів у другому файлі: {len(queries):,}", 15)

        mode = detect_comparison_mode(query_records)

        if mode == "genome":
            set_status(task_id, "coverage",
                       "Вирівнюємо і порівнюємо геноми...", 25)

            genome2 = queries[0]
            snps, coverage, similarity, win_sim, positions, cov_pct, anchors = \
                compare_genomes_window(reference, genome2)

            # ── Зберігаємо вирівняну послідовність для viewer'а ──
            # Це дозволяє alignment_chunk читати готовий файл
            # замість повторного вирівнювання при кожному запиті
            set_status(task_id, "consensus",
                       "Зберігаємо вирівнювання для viewer'а...", 62)
            aligned, _ = align_genome2_to_genome1(reference, genome2)
            aligned_path = os.path.join(result_dir, "genome2_aligned.txt")
            with open(aligned_path, "w") as f:
                f.write(aligned)

            # ── Зберігаємо індекс блоків з мутаціями ──
            # Браузер використовує його замість повного сканування
            import json as _json
            _diff_index = {}
            for _cl in [1200, 3000, 6000]:
                _chunks = []
                for _cs in range(0, len(reference), _cl):
                    _s1 = reference[_cs:_cs + _cl]
                    _s2 = aligned[_cs:_cs + _cl]
                    if any(a != 'N' and b != 'N' and a != b
                           for a, b in zip(_s1, _s2)):
                        _chunks.append(_cs)
                _diff_index[str(_cl)] = _chunks
            with open(os.path.join(result_dir, "diff_index.json"), "w") as _f:
                _json.dump(_diff_index, _f)

            set_status(task_id, "consensus",
                       f"Знайдено {len(snps):,} SNP, схожість {similarity}%", 65)

            mapped_count = 1
            num_contigs  = 1

            set_status(task_id, "snp", f"Покриття: {cov_pct}%", 75)

        else:
            set_status(task_id, "coverage",
                       f"Вирівнюємо {len(queries):,} контигів...", 25)

            coverage, mapped = build_coverage(queries, reference)
            covered      = sum(1 for c in coverage if c > 0)
            cov_pct      = round(covered / len(reference) * 100, 2)
            mapped_count = len(mapped)
            num_contigs  = len(queries)
            anchors      = []

            set_status(task_id, "consensus",
                       f"Зіставлено {mapped_count:,}, покриття {cov_pct}%", 45)

            consensus  = build_consensus(len(reference), mapped)
            similarity = calculate_similarity(consensus, reference)

            set_status(task_id, "snp",
                       f"Схожість {similarity}%, шукаємо SNP...", 65)

            snps = find_snps(consensus, reference)

            win_sim   = []
            positions = []
            for s in range(0, len(reference), 1000):
                w_ref = reference[s:s + 1000]
                w_con = consensus[s:s + 1000]
                win_sim.append(calculate_similarity(w_con, w_ref))
                positions.append(s)

            # Для режиму контигів зберігаємо consensus як вирівнювання
            aligned_path = os.path.join(result_dir, "genome2_aligned.txt")
            with open(aligned_path, "w") as f:
                f.write(consensus)

            save_consensus(consensus, result_dir)

        # ── Графіки ──
        set_status(task_id, "plots",
                   f"Будуємо графіки ({len(snps):,} SNP)...", 80)

        compare_db = build_compare_dashboard(
            snps, coverage, win_sim, positions, len(reference), mode
        )

        dotplot_url = ""
        summary_url = ""

        if mode == "genome" and anchors:
            plot_dotplot(anchors, len(reference), result_dir)
            plot_summary(snps, win_sim, positions, anchors,
                         len(reference), result_dir)
            save_anchors(anchors, result_dir)
            base = settings.MEDIA_URL + "results/" + task_id + "/"
            dotplot_url = base + "dotplot.png"
            summary_url = base + "summary_plot.png"

        save_snps(snps, result_dir)

        result_url = settings.MEDIA_URL + "results/" + task_id + "/"

        set_status(task_id, "done", "Порівняння завершено!", 100, done=True,
                   result={
                       "mode":               mode,
                       "reference_length":   len(reference),
                       "num_contigs":        num_contigs,
                       "mapped_contigs":     mapped_count,
                       "covered_bp":         sum(1 for c in coverage if c > 0),
                       "coverage_pct":       cov_pct,
                       "similarity":         similarity,
                       "num_snps":           len(snps),
                       "compare_dashboard": compare_db,
                       "dotplot_url":        dotplot_url,
                       "summary_url":        summary_url,
                       "snps_url":           result_url + "snps.csv",
                       "consensus_url":      result_url + "assembled_consensus.fasta"
                                             if mode == "contigs" else "",
                   })

    except Exception as e:
        set_status(task_id, "error", str(e), 0, done=True, error=str(e))


# ─────────────────────────────────────────
# COMPARE VIEWS
# ─────────────────────────────────────────

def compare(request):
    return render(request, 'webapp/compare.html', {"form": CompareForm()})

@require_POST
def compare_start(request):
    query_file = request.FILES.get("query_file")

    if not query_file:
        return JsonResponse(
            {"error": "Завантажте FASTA файл зразка."}, status=400)

    if not query_file.name.lower().endswith((".fasta", ".fa", ".fna")):
        return JsonResponse(
            {"error": f"Файл {query_file.name} має бути у форматі FASTA."},
            status=400)

    task_id    = str(uuid.uuid4())[:8]
    upload_dir = os.path.join(settings.MEDIA_ROOT, "uploads", task_id)
    result_dir = os.path.join(settings.MEDIA_ROOT, "results", task_id)
    os.makedirs(upload_dir, exist_ok=True)
    os.makedirs(result_dir, exist_ok=True)

    # ── Зберігаємо файл зразка ──────────────────────────────────
    query_saved = "query_" + query_file.name
    query_path  = os.path.join(upload_dir, query_saved)
    with open(query_path, "wb+") as f:
        for chunk in query_file.chunks():
            f.write(chunk)

    # ── Отримуємо референс (файл або NCBI) ──────────────────────
    source = request.POST.get("reference_source", "file")

    if source == "ncbi":
        accession = request.POST.get("ncbi_accession", "").strip()
        email     = request.POST.get("ncbi_email", "").strip()

        if not accession or not email:
            return JsonResponse(
                {"error": "Введіть accession номер і email для NCBI."},
                status=400)

        ref_filename = f"reference_{accession}.fasta"
        ref_path     = os.path.join(upload_dir, ref_filename)

        try:
            fetch_reference_from_ncbi(accession, email, ref_path)
        except Exception as e:
            return JsonResponse(
                {"error": f"Помилка завантаження з NCBI ({accession}): {e}"},
                status=400)

    else:  # source == "file"
        ref_file = request.FILES.get("reference_file")

        if not ref_file:
            return JsonResponse(
                {"error": "Завантажте FASTA файл референсу."}, status=400)

        if not ref_file.name.lower().endswith((".fasta", ".fa", ".fna")):
            return JsonResponse(
                {"error": f"Файл {ref_file.name} має бути у форматі FASTA."},
                status=400)

        ref_filename = "reference_" + ref_file.name
        ref_path     = os.path.join(upload_dir, ref_filename)
        with open(ref_path, "wb+") as f:
            for chunk in ref_file.chunks():
                f.write(chunk)

    # ── Запускаємо фонову задачу ─────────────────────────────────
    TASKS[task_id] = {
        "step":           "started",
        "message":        "Запускаємо порівняння...",
        "progress":       0,
        "done":           False,
        "error":          None,
        "result":         None,
        "ref_filename":   ref_filename,
        "query_filename": query_saved,
    }

    threading.Thread(
        target=run_compare_task,
        args=(task_id, ref_path, query_path, result_dir),
        daemon=True,
    ).start()
    return JsonResponse({"task_id": task_id})


def compare_status(request):
    task_id = request.GET.get("task_id")
    if not task_id or task_id not in TASKS:
        return JsonResponse({"error": "Задачу не знайдено."}, status=404)
    return JsonResponse(TASKS[task_id])


# ─────────────────────────────────────────
# PAIRWISE COMPARE
# ─────────────────────────────────────────

def pairwise_compare_view(request):
    if request.method == "GET":
        return render(request, 'webapp/pairwise_compare.html')

    file1 = request.FILES.get("fasta1")
    file2 = request.FILES.get("fasta2")

    if not file1 or not file2:
        return JsonResponse(
            {"error": "Обидва FASTA файли є обов'язковими."}, status=400)

    try:
        id1, seq1 = _read_single_fasta(file1)
        id2, seq2 = _read_single_fasta(file2)
    except ValueError as e:
        return JsonResponse({"error": str(e)}, status=400)

    try:
        result = pairwise_compare(seq1, seq2, id1=id1, id2=id2)
    except ValueError as e:
        return JsonResponse({"error": str(e)}, status=400)
    except Exception as e:
        return JsonResponse(
            {"error": f"Помилка вирівнювання: {e}"}, status=500)

    result["id1"] = id1
    result["id2"] = id2
    return JsonResponse(result)


def _read_single_fasta(uploaded_file):
    content = uploaded_file.read().decode("utf-8", errors="ignore")
    records = list(SeqIO.parse(StringIO(content), "fasta"))
    if not records:
        raise ValueError(
            f"Файл «{uploaded_file.name}» не містить FASTA-записів.")
    if len(records) > 1:
        raise ValueError(
            f"Файл «{uploaded_file.name}» містить {len(records)} записів. "
            "Для попарного порівняння завантажте файл з однією послідовністю.")
    return records[0].id, str(records[0].seq).upper()


# ─────────────────────────────────────────
# REFERENCE ASSEMBLY
# ─────────────────────────────────────────

def run_reference_assembly_task(task_id, contigs_path, reference_path):
    try:
        set_status(task_id, "loading", "Читаємо файли...", 10)
        ref_records    = parse_fasta(reference_path)
        reference      = str(ref_records[0].seq).upper()
        contig_records = parse_fasta(contigs_path)
        contigs        = [str(r.seq).upper() for r in contig_records]

        set_status(task_id, "coverage",
                   "Вирівнюємо контиги до референсу...", 30)
        coverage, mapped = build_coverage(contigs, reference)
        covered          = sum(1 for c in coverage if c > 0)

        set_status(task_id, "consensus",
                   f"Покрито {covered:,} bp — будуємо консенсус...", 65)
        consensus  = build_consensus(len(reference), mapped)
        result_dir = os.path.dirname(reference_path)
        save_consensus(consensus, result_dir)

        result_url = settings.MEDIA_URL + "results/" + task_id + "/"
        set_status(task_id, "done", "Готово!", 100, done=True,
                   result={
                       "consensus_url":    result_url + "assembled_consensus.fasta",
                       "covered_bp":       covered,
                       "coverage_pct":     round(covered / len(reference) * 100, 2),
                       "reference_length": len(reference),
                   })
    except Exception as e:
        set_status(task_id, "error", str(e), 0, done=True, error=str(e))


@require_POST
def reference_assembly_start(request):
    original_task_id = request.POST.get("task_id")
    source           = request.POST.get("source", "file")

    if not original_task_id or original_task_id not in TASKS:
        return JsonResponse(
            {"error": "Задачу збірки не знайдено."}, status=400)

    upload_dir = os.path.join(
        settings.MEDIA_ROOT, "uploads", original_task_id)
    os.makedirs(upload_dir, exist_ok=True)

    if source == "file":
        ref_file = request.FILES.get("reference_file")
        if not ref_file:
            return JsonResponse({"error": "Оберіть FASTA файл."}, status=400)
        reference_path = os.path.join(upload_dir, ref_file.name)
        with open(reference_path, "wb+") as f:
            for chunk in ref_file.chunks():
                f.write(chunk)
    else:
        accession = request.POST.get("ncbi_accession", "").strip()
        email     = request.POST.get("ncbi_email", "").strip()
        if not accession or not email:
            return JsonResponse(
                {"error": "Введіть accession і email."}, status=400)
        reference_path = os.path.join(upload_dir, f"{accession}.fasta")
        try:
            fetch_reference_from_ncbi(accession, email, reference_path)
        except Exception as e:
            return JsonResponse(
                {"error": f"Помилка NCBI: {e}"}, status=400)

    contigs_path = os.path.join(
        settings.MEDIA_ROOT, "results", original_task_id, "contigs.fasta")
    if not os.path.exists(contigs_path):
        return JsonResponse({"error": "Контиги не знайдено."}, status=400)

    task_id = str(uuid.uuid4())[:8]
    set_status(task_id, "started", "Запускаємо...", 0)
    threading.Thread(
        target=run_reference_assembly_task,
        args=(task_id, contigs_path, reference_path),
        daemon=True,
    ).start()
    return JsonResponse({"task_id": task_id})


def reference_assembly_status(request):
    task_id = request.GET.get("task_id")
    if not task_id or task_id not in TASKS:
        return JsonResponse({"error": "Задачу не знайдено."}, status=404)
    return JsonResponse(TASKS[task_id])


# ─────────────────────────────────────────
# ALIGNMENT VIEWER
# ─────────────────────────────────────────

def alignment_diff_index(request):
    """
    Повертає список стартових позицій блоків з мутаціями.
    Будується один раз під час порівняння і зберігається у diff_index.json.
    Браузер використовує його замість повільного посторінкового сканування.
    """
    task_id   = request.GET.get("task_id")
    chunk_len = request.GET.get("chunk_len", "3000")

    if not task_id or task_id not in TASKS:
        return JsonResponse({"error": "Задачу не знайдено."}, status=404)

    result_dir = os.path.join(settings.MEDIA_ROOT, "results", task_id)
    index_path = os.path.join(result_dir, "diff_index.json")

    if os.path.exists(index_path):
        with open(index_path) as f:
            index = json.load(f)
        # Знаходимо найближчий розмір чанку
        cl  = str(chunk_len)
        available = list(index.keys())
        if cl not in index:
            # Беремо найближчий
            cl = min(available, key=lambda x: abs(int(x) - int(chunk_len)))
        chunks = index.get(cl, [])
        return JsonResponse({"chunks": chunks, "total": len(chunks)})

    # Якщо файл не знайдено — рахуємо наживо
    aligned_path = os.path.join(result_dir, "genome2_aligned.txt")
    task_data    = TASKS[task_id]
    upload_dir   = os.path.join(settings.MEDIA_ROOT, "uploads", task_id)
    ref_filename = task_data.get("ref_filename", "")

    if not ref_filename or not os.path.exists(aligned_path):
        return JsonResponse({"error": "Файли не знайдено."}, status=404)

    def read_seq(path):
        with open(path) as f:
            lines = f.readlines()
        return "".join(l.strip() for l in lines if not l.startswith(">")).upper()

    genome1 = read_seq(os.path.join(upload_dir, ref_filename))
    aligned = open(aligned_path).read().strip().upper()

    cl_int  = int(chunk_len)
    chunks  = []
    for cs in range(0, len(genome1), cl_int):
        s1 = genome1[cs:cs + cl_int]
        s2 = aligned[cs:cs + cl_int]
        if any(a != 'N' and b != 'N' and a != b for a, b in zip(s1, s2)):
            chunks.append(cs)

    return JsonResponse({"chunks": chunks, "total": len(chunks)})


def alignment_viewer(request):
    task_id = request.GET.get("task_id")
    if not task_id or task_id not in TASKS:
        return render(request, 'webapp/alignment_viewer.html', {
            "error": "Задачу не знайдено. Спочатку виконайте порівняння."
        })

    task = TASKS[task_id]
    if not task.get("done") or task.get("error"):
        return render(request, 'webapp/alignment_viewer.html', {
            "error": "Порівняння ще не завершено або сталась помилка."
        })

    result = task.get("result", {})
    return render(request, 'webapp/alignment_viewer.html', {
        "task_id":          task_id,
        "reference_length": result.get("reference_length", 0),
        "num_snps":         result.get("num_snps", 0),
        "similarity":       result.get("similarity", 0),
        "mode":             result.get("mode", "genome"),
        "error":            None,
    })


def alignment_chunk(request):
    """
    Повертає шматок вирівнювання для viewer'а.
    Читає genome2_aligned.txt збережений під час порівняння —
    тому статистика і viewer завжди показують одне й те саме,
    і не треба повторно запускати вирівнювання (4 сек) при кожному запиті.
    """
    task_id   = request.GET.get("task_id")
    start     = int(request.GET.get("start", 0))
    chunk_len = int(request.GET.get("chunk_len", 5000))
    line_len  = int(request.GET.get("line_len", 60))

    if not task_id or task_id not in TASKS:
        return JsonResponse({"error": "Задачу не знайдено."}, status=404)

    task_data  = TASKS[task_id]
    upload_dir = os.path.join(settings.MEDIA_ROOT, "uploads", task_id)
    result_dir = os.path.join(settings.MEDIA_ROOT, "results", task_id)

    # ── Читаємо референс ──
    ref_filename   = task_data.get("ref_filename")
    query_filename = task_data.get("query_filename")

    if not ref_filename or not query_filename:
        fasta_files = sorted([
            f for f in os.listdir(upload_dir)
            if f.endswith((".fasta", ".fa", ".fna"))
        ])
        if len(fasta_files) < 2:
            return JsonResponse({"error": "Файли не знайдено."}, status=404)
        ref_filename   = fasta_files[0]
        query_filename = fasta_files[1]

    ref_path = os.path.join(upload_dir, ref_filename)
    if not os.path.exists(ref_path):
        return JsonResponse({"error": "Файл референсу не знайдено."}, status=404)

    def read_fasta_seq(path):
        with open(path) as f:
            lines = f.readlines()
        return "".join(l.strip() for l in lines
                       if not l.startswith(">")).upper()

    genome1 = read_fasta_seq(ref_path)

    # ── Читаємо вирівняну послідовність ──
    # Спочатку шукаємо збережений файл (швидко, точно)
    # Якщо немає — рахуємо наново (fallback для старих задач)
    aligned_path = os.path.join(result_dir, "genome2_aligned.txt")

    if os.path.exists(aligned_path):
        with open(aligned_path) as f:
            genome2_aligned = f.read().strip().upper()
        # Паддінг якщо довжини не збігаються
        if len(genome2_aligned) < len(genome1):
            genome2_aligned += "N" * (len(genome1) - len(genome2_aligned))
    else:
        # Fallback — рахуємо наново
        query_path = os.path.join(upload_dir, query_filename)
        if not os.path.exists(query_path):
            return JsonResponse(
                {"error": "Файли не знайдено на диску."}, status=404)
        genome2 = read_fasta_seq(query_path)
        genome2_aligned, _ = align_genome2_to_genome1(genome1, genome2)

    # ── Формуємо шматок вирівнювання ──
    end    = min(start + chunk_len, len(genome1))
    chunk1 = genome1[start:end]
    chunk2 = genome2_aligned[start:end]

    lines_data = []
    for i in range(0, len(chunk1), line_len):
        seg1 = chunk1[i:i + line_len]
        seg2 = chunk2[i:i + line_len]
        n    = min(len(seg1), len(seg2))
        seg1, seg2 = seg1[:n], seg2[:n]

        match_line   = []
        has_real_snp = False
        for a, b in zip(seg1, seg2):
            if a == "N" or b == "N":
                match_line.append(" ")       # N — не рахуємо як мутацію
            elif a == b:
                match_line.append("|")
            else:
                match_line.append(" ")
                has_real_snp = True          # справжній SNP або gap
        match_line = "".join(match_line)

        def colorize(s1, s2):
            out = []
            for a, b in zip(s1, s2):
                if a == "N" or b == "N":
                    out.append({"char": a, "type": "n"})
                elif a == b:
                    out.append({"char": a, "type": "match"})
                elif a == "-" or b == "-":
                    out.append({"char": a, "type": "gap"})
                else:
                    out.append({"char": a, "type": "snp"})
            return out

        lines_data.append({
            "position": start + i + 1,
            "seq1":     colorize(seg1, seg2),
            "match":    match_line,
            "seq2":     colorize(seg2, seg1),
            "has_diff": has_real_snp,
        })

    return JsonResponse({
        "lines":     lines_data,
        "start":     start,
        "end":       end,
        "total":     len(genome1),
        "chunk_len": chunk_len,
        "line_len":  line_len,
    })