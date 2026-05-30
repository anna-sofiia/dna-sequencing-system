import os
from collections import defaultdict, Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

def get_kmers(sequence, k):
    seq = str(sequence).strip().upper()
    return [seq[i:i + k] for i in range(len(seq) - k + 1)]

# ПОБУДОВА ГРАФУ

def build_de_bruijn_graph(reads, k=31, min_count=2):
    kmer_counts = defaultdict(int)

    for read in reads:
        for kmer in get_kmers(read.seq, k):
            if "N" not in kmer:
                kmer_counts[kmer] += 1

    filtered = {
        kmer: count
        for kmer, count in kmer_counts.items()
        if count >= min_count
    }

    graph      = defaultdict(list)
    edge_count = defaultdict(int)

    for kmer, count in filtered.items():
        prefix = kmer[:-1]
        suffix = kmer[1:]
        graph[prefix].append(suffix)
        edge_count[(prefix, suffix)] += count

    total_kmers  = sum(kmer_counts.values())
    unique_kmers = len(kmer_counts)

    print(f"  Параметр k = {k}")
    print(f"  Всього k-мерів: {total_kmers:,}")
    print(f"  Унікальних k-мерів: {unique_kmers:,}")
    print(f"  Після фільтрації (≥{min_count}): {len(filtered):,}")
    print(f"  Вузлів у графі: {len(graph):,}")
    print(f"  Ребер у графі: {sum(len(v) for v in graph.values()):,}")

    kmer_freq_values = list(kmer_counts.values())
    del kmer_counts

    return graph, edge_count, kmer_freq_values

# ЗБІРКА КОНТИГІВ

def sequence_from_path(path):
    if not path:
        return ""
    sequence = path[0]
    for node in path[1:]:
        sequence += node[-1]
    return sequence


def assemble_contigs(graph, edge_count, min_contig_length=200):

    in_degree  = defaultdict(int)
    out_degree = defaultdict(int)

    for node, neighbors in graph.items():
        out_degree[node] = len(neighbors)
        for neighbor in neighbors:
            in_degree[neighbor] += 1

    def is_branching(node):
        return in_degree[node] != 1 or out_degree[node] != 1

    visited_edges = set()
    contigs       = []
    all_nodes     = set(graph.keys()) | set(in_degree.keys())
    start_nodes   = [
        node for node in all_nodes
        if is_branching(node) and out_degree.get(node, 0) > 0
    ]

    for start in start_nodes:
        for first in graph.get(start, []):
            edge = (start, first)
            if edge in visited_edges:
                continue

            path    = [start]
            current = start
            nxt     = first

            while True:
                edge = (current, nxt)
                if edge in visited_edges:
                    break
                visited_edges.add(edge)
                path.append(nxt)

                if is_branching(nxt):
                    break

                followers = graph.get(nxt, [])
                if len(followers) != 1:
                    break

                current = nxt
                nxt     = followers[0]

            if len(path) > 1:
                sequence = sequence_from_path(path)
                if len(sequence) >= min_contig_length:
                    contigs.append(sequence)

    return contigs, dict(in_degree), dict(out_degree)


# СТАТИСТИКА

def calculate_n50(contigs):
    if not contigs:
        return 0
    lengths     = sorted([len(c) for c in contigs], reverse=True)
    total       = sum(lengths)
    current_sum = 0
    for length in lengths:
        current_sum += length
        if current_sum >= total * 0.5:
            return length
    return lengths[-1]


def assembly_statistics(contigs):
    if not contigs:
        return {}
    lengths = [len(c) for c in contigs]
    return {
        "num_contigs":  len(contigs),
        "total_length": sum(lengths),
        "max_contig":   max(lengths),
        "min_contig":   min(lengths),
        "avg_contig":   round(sum(lengths) / len(lengths)),
        "n50":          calculate_n50(contigs),
    }


# ГРАФІКИ

def _plot_kmer_frequency(ax, kmer_counts, min_count):
    raw = kmer_counts.values() if isinstance(kmer_counts, dict) else kmer_counts
    vals = [v for v in raw if 1 <= v <= 80]

    ax.hist(vals, bins=range(1, 82), color='#4C9BE8',
            edgecolor='none', alpha=0.6, label='Всі k-мери')
    filtered_vals = [v for v in vals if v >= min_count]
    ax.hist(filtered_vals, bins=range(1, 82), color='#4CE896',
            edgecolor='none', alpha=0.7, label=f'Залишились (≥{min_count})')
    ax.axvline(min_count - 0.5, color='#E8444C', linewidth=2,
               linestyle='--', label=f'Поріг = {min_count}')

    ax.set_title('Розподіл частот k-мерів', fontweight='bold')
    ax.set_xlabel('Частота входжень k-мера')
    ax.set_ylabel('Кількість унікальних k-мерів')
    ax.set_yscale('log')
    ax.legend(fontsize=9)
    ax.text(0.02, 0.95,
            'Лівий пік — помилки секвенування\nПравий — реальне покриття',
            transform=ax.transAxes, fontsize=8, color='#555', va='top',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='#f0f4ff',
                      edgecolor='#ccc', alpha=0.8))


def _plot_node_degrees(ax, in_degree, out_degree, graph):
    all_nodes = set(graph.keys()) | set(in_degree.keys())
    degrees   = [in_degree.get(n, 0) + out_degree.get(n, 0) for n in all_nodes]

    deg_capped = [min(d, 4) for d in degrees]
    counter    = Counter(deg_capped)
    xs         = [0, 1, 2, 3, 4]
    ys         = [counter.get(x, 0) for x in xs]
    labels     = ['0', '1', '2', '3', '4+']
    colors_bar = ['#888780', '#4C9BE8', '#1D9E75', '#7F77DD', '#E8744C']

    ax.bar(xs, ys, color=colors_bar, edgecolor='white', linewidth=0.5)
    ax.set_title('Ступені вузлів графу', fontweight='bold')
    ax.set_xlabel('Сумарний ступінь (in + out)')
    ax.set_ylabel('Кількість вузлів')
    ax.set_xticks(xs)
    ax.set_xticklabels(labels)
    if max(ys) > 0:
        ax.set_yscale('log')

    from matplotlib.patches import Patch
    ax.legend(handles=[
        Patch(color='#888780', label='Тупик (ізольований)'),
        Patch(color='#4C9BE8', label='Лінійний'),
        Patch(color='#1D9E75', label='Просте розгалуж.'),
        Patch(color='#7F77DD', label='Складне'),
        Patch(color='#E8744C', label='Вузол повтору'),
    ], fontsize=7, loc='upper right')


def _plot_edge_coverage(ax, edge_count):
    if not edge_count:
        ax.text(0.5, 0.5, 'Немає даних', ha='center', va='center',
                transform=ax.transAxes)
        ax.set_title('Покриття ребер графу', fontweight='bold')
        return

    vals    = list(edge_count.values())
    max_val = min(int(np.percentile(vals, 98)), 150)

    ax.hist(vals, bins=50, range=(1, max_val),
            color='#4CE8B4', edgecolor='none', alpha=0.85)
    median_v = np.median(vals)
    mean_v   = np.mean(vals)
    ax.axvline(median_v, color='#E8444C', linewidth=1.5,
               linestyle='--', label=f'Медіана = {median_v:.0f}')
    ax.axvline(mean_v, color='#F59E0B', linewidth=1.5,
               linestyle=':', label=f'Середнє = {mean_v:.0f}')

    ax.set_title('Покриття ребер графу', fontweight='bold')
    ax.set_xlabel('Покриття ребра (к-сть рідів)')
    ax.set_ylabel('Кількість ребер')
    ax.legend(fontsize=9)


def _plot_graph_mini(ax, graph, in_degree, out_degree, n_nodes=35):
    try:
        import networkx as nx
        import random
    except ImportError:
        ax.text(0.5, 0.5, 'pip install networkx', ha='center', va='center',
                transform=ax.transAxes)
        ax.set_title('Граф де Брюйна')
        return

    G = nx.DiGraph()
    for node, neighbors in graph.items():
        for nb in neighbors:
            G.add_edge(node, nb)

    if len(G.nodes) == 0:
        ax.text(0.5, 0.5, 'Граф порожній', ha='center', va='center',
                transform=ax.transAxes)
        return

    undirected = G.to_undirected()
    components = list(nx.connected_components(undirected))
    if not components:
        return

    largest_component = max(components, key=len)
    component_nodes   = list(largest_component)

    if len(component_nodes) > n_nodes:
        component_nodes = random.sample(component_nodes, n_nodes)

    subgraph = G.subgraph(component_nodes).copy()
    pos      = nx.spring_layout(subgraph, seed=42, k=0.7)

    linear_nodes, branch_nodes, dead_nodes = [], [], []
    for node in subgraph.nodes():
        indeg  = in_degree.get(node, 0)
        outdeg = out_degree.get(node, 0)
        if indeg == 1 and outdeg == 1:
            linear_nodes.append(node)
        elif indeg == 0 or outdeg == 0:
            dead_nodes.append(node)
        else:
            branch_nodes.append(node)

    nx.draw_networkx_edges(subgraph, pos, ax=ax, edge_color='#94a3b8',
                           arrows=True, arrowsize=12, width=1.4, alpha=0.75,
                           connectionstyle='arc3,rad=0.05')
    nx.draw_networkx_nodes(subgraph, pos, nodelist=linear_nodes,
                           node_color='#60a5fa', node_size=180, ax=ax,
                           edgecolors='white', linewidths=1)
    nx.draw_networkx_nodes(subgraph, pos, nodelist=branch_nodes,
                           node_color='#22c55e', node_size=240, ax=ax,
                           edgecolors='white', linewidths=1.2)
    nx.draw_networkx_nodes(subgraph, pos, nodelist=dead_nodes,
                           node_color='#f97316', node_size=220, ax=ax,
                           edgecolors='white', linewidths=1.2)

    short_labels = {n: (n[:8] + '...') if len(n) > 8 else n
                    for n in subgraph.nodes()}
    nx.draw_networkx_labels(subgraph, pos, labels=short_labels,
                            font_size=7, ax=ax, font_color='#0f172a')

    ax.set_title('Фрагмент графу де Брюйна', fontsize=12, fontweight='bold')
    ax.set_facecolor('#f8fbff')
    ax.axis('off')


def _plot_nx_stats(ax, contigs):
    lengths    = sorted([len(c) for c in contigs], reverse=True)
    total      = sum(lengths)
    cumulative = []
    current    = 0
    nx_lines   = {thresh: None for thresh in [10, 25, 50, 75, 90]}

    for i, l in enumerate(lengths):
        current += l
        pct = current / total * 100
        cumulative.append(pct)
        for thresh in [10, 25, 50, 75, 90]:
            if nx_lines[thresh] is None and pct >= thresh:
                nx_lines[thresh] = (i + 1, lengths[i])

    ax.plot(range(1, len(cumulative) + 1), cumulative,
            color='#4C9BE8', linewidth=2)
    ax.fill_between(range(1, len(cumulative) + 1), cumulative,
                    color='#4C9BE8', alpha=0.15)

    colors_nx = ['#4CE896', '#8BE8C4', '#E8444C', '#F59E0B', '#4C9BE8']
    for (thresh, info), col in zip(nx_lines.items(), colors_nx):
        if info:
            cnt, length = info
            ax.axvline(cnt, color=col, linewidth=1.2, linestyle='--', alpha=0.9,
                       label=f'N{thresh} = {length:,} bp ({cnt:,} контигів)')

    ax.set_title('Кумулятивна довжина + N-статистики', fontweight='bold')
    ax.set_xlabel('Кількість контигів')
    ax.set_ylabel('Кумулятивна довжина (%)')
    ax.set_ylim(0, 105)
    ax.legend(fontsize=8)


# ГОЛОВНА ФУНКЦІЯ ПОБУДОВИ ГРАФІКІВ

def plot_assembly_results(contigs, stats, output_dir=".",
                          kmer_counts=None, edge_count=None,
                          in_degree=None, out_degree=None,
                          graph=None, min_count=2):
    fig = plt.figure(figsize=(20, 16))
    gs  = gridspec.GridSpec(3, 3, figure=fig, hspace=0.45, wspace=0.35)
    fig.suptitle("Збірка геному через граф де Брюйна",
                 fontsize=15, fontweight="bold")

    lengths = sorted([len(c) for c in contigs], reverse=True)

    # 1. Розподіл частот k-мерів
    ax1 = fig.add_subplot(gs[0, :2])
    if kmer_counts:
        _plot_kmer_frequency(ax1, kmer_counts, min_count)
    else:
        ax1.text(0.5, 0.5, 'Передайте kmer_counts у plot_assembly_results',
                 ha='center', va='center', transform=ax1.transAxes,
                 color='#888', fontsize=10)
        ax1.set_title('Розподіл частот k-мерів', fontweight='bold')

    # 2. Ступені вузлів
    ax2 = fig.add_subplot(gs[0, 2])
    if in_degree is not None and out_degree is not None and graph is not None:
        _plot_node_degrees(ax2, in_degree, out_degree, graph)
    else:
        ax2.text(0.5, 0.5, 'Передайте in_degree / out_degree / graph',
                 ha='center', va='center', transform=ax2.transAxes,
                 color='#888', fontsize=9)
        ax2.set_title('Ступені вузлів графу', fontweight='bold')

    # 3. Покриття ребер
    ax3 = fig.add_subplot(gs[1, 0])
    if edge_count:
        _plot_edge_coverage(ax3, edge_count)
    else:
        ax3.text(0.5, 0.5, 'Передайте edge_count',
                 ha='center', va='center', transform=ax3.transAxes,
                 color='#888', fontsize=10)
        ax3.set_title('Покриття ребер графу', fontweight='bold')

    # 4. Довжини контигів
    ax4 = fig.add_subplot(gs[1, 1])
    show_n = min(len(lengths), 500)
    ax4.bar(range(show_n), lengths[:show_n],
            color='#4C9BE8', edgecolor='none', width=1)
    ax4.axhline(stats['n50'], color='#E8444C', linewidth=2,
                linestyle='--', label=f"N50 = {stats['n50']:,} bp")
    ax4.set_title(f'Довжини контигів (топ {show_n:,})', fontweight='bold')
    ax4.set_xlabel('Контиг (за спаданням довжини)')
    ax4.set_ylabel('Довжина (bp)')
    ax4.legend(fontsize=9)

    # 5. Мінівізуалізація графу
    ax5 = fig.add_subplot(gs[1, 2])
    if graph is not None and in_degree is not None and out_degree is not None:
        _plot_graph_mini(ax5, graph, in_degree, out_degree, n_nodes=35)
    else:
        ax5.text(0.5, 0.5, 'Передайте graph / in_degree / out_degree',
                 ha='center', va='center', transform=ax5.transAxes,
                 color='#888', fontsize=9)
        ax5.set_title('Структура графу', fontweight='bold')

    # 6. Кумулятивна + N-статистики
    ax6 = fig.add_subplot(gs[2, :2])
    _plot_nx_stats(ax6, contigs)

    # 7. Зведена таблиця
    ax7 = fig.add_subplot(gs[2, 2])
    ax7.axis('off')

    branch_count = 0
    if in_degree is not None and out_degree is not None and graph is not None:
        all_nodes = set(graph.keys()) | set(in_degree.keys())
        branch_count = sum(
            1 for n in all_nodes
            if in_degree.get(n, 0) + out_degree.get(n, 0) > 2
        )

    rows = [
        ['Кількість контигів',  f"{stats['num_contigs']:,}"],
        ['Загальна довжина',    f"{stats['total_length']:,} bp"],
        ['Найдовший контиг',    f"{stats['max_contig']:,} bp"],
        ['Найкоротший контиг',  f"{stats['min_contig']:,} bp"],
        ['Середня довжина',     f"{stats['avg_contig']:,} bp"],
        ['N50',                 f"{stats['n50']:,} bp"],
    ]
    if branch_count:
        rows.append(['Розгалужень у графі', f'{branch_count:,}'])

    table = ax7.table(cellText=rows,
                      colLabels=['Параметр', 'Значення'],
                      loc='center', cellLoc='left')
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.2, 1.9)

    for j in range(2):
        table[0, j].set_facecolor('#4C9BE8')
        table[0, j].set_text_props(color='white', fontweight='bold')
    n50_row = 6
    table[n50_row, 0].set_facecolor('#fff3cd')
    table[n50_row, 1].set_facecolor('#fff3cd')
    table[n50_row, 1].set_text_props(fontweight='bold')
    ax7.set_title('Статистика збірки', fontweight='bold')

    out_path = os.path.join(output_dir, "de_bruijn_assembly.png")
    plt.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close()

    # ── Формуємо дані для JS-дашборду ──────────────────────────

    sorted_lengths = sorted([len(c) for c in contigs], reverse=True)
    top_n          = min(500, len(sorted_lengths))

    # Кумулятивна крива
    total_len  = sum(sorted_lengths)
    cumulative = []
    s = 0
    for i, l in enumerate(sorted_lengths):
        s += l
        cumulative.append({"x": i + 1, "y": round(s / total_len * 100, 2)})

    # Розподіл довжин по бінах
    bins       = [200, 500, 1000, 2000, 5000, 10000, 50000, float('inf')]
    bin_labels = ['200–500', '500–1k', '1k–2k', '2k–5k', '5k–10k', '10k–50k', '50k+']
    bin_counts = [0] * len(bin_labels)
    for l in sorted_lengths:
        for i, b in enumerate(bins[:-1]):
            if b <= l < bins[i + 1]:
                bin_counts[i] += 1
                break

    # k-мер частоти
    if kmer_counts:
        raw          = kmer_counts.values() if isinstance(kmer_counts, dict) else kmer_counts
        freq_counter = Counter(min(v, 80) for v in raw if 1 <= v <= 80)
        kmer_labels  = [str(i) for i in range(1, 41)]
        kmer_values  = [freq_counter.get(i, 0) for i in range(1, 41)]
    else:
        kmer_labels, kmer_values = [], []

    # Покриття ребер
    if edge_count:
        ec_vals     = list(edge_count.values())
        ec_counter  = Counter(min(v, 50) for v in ec_vals)
        ec_labels   = [str(i) for i in range(1, 21)]
        ec_values   = [ec_counter.get(i, 0) for i in range(1, 21)]
    else:
        ec_labels, ec_values = [], []

    # Ступені вузлів
    if in_degree is not None and out_degree is not None and graph is not None:
        all_nodes    = set(graph.keys()) | set(in_degree.keys())
        deg_labels   = ['0', '1', '2', '3', '4+']
        deg_counter  = Counter(
            min(in_degree.get(n, 0) + out_degree.get(n, 0), 4)
            for n in all_nodes
        )
        deg_values   = [deg_counter.get(i, 0) for i in range(5)]
        branch_count = sum(
            1 for n in all_nodes
            if in_degree.get(n, 0) + out_degree.get(n, 0) > 2
        )
    else:
        deg_labels, deg_values, branch_count = ['0', '1', '2', '3', '4+'], [0] * 5, 0

    # Попередній перегляд графу — BFS для зв'язного фрагменту
    graph_nodes, graph_edges = [], []
    if graph is not None and in_degree is not None and out_degree is not None:
        start = next((n for n in graph if graph[n]), None)
        if start:
            visited = set()
            queue   = [start]
            while queue and len(visited) < 60:
                node = queue.pop(0)
                if node in visited:
                    continue
                visited.add(node)
                for nb in graph.get(node, []):
                    if len(visited) < 60:
                        queue.append(nb)

            for node in visited:
                deg = in_degree.get(node, 0) + out_degree.get(node, 0)
                if out_degree.get(node, 0) > 1 or in_degree.get(node, 0) > 1:
                    ntype = 'branch'
                elif out_degree.get(node, 0) == 0 or in_degree.get(node, 0) == 0:
                    ntype = 'dead_end'
                else:
                    ntype = 'linear'
                graph_nodes.append({
                    "id": node, "label": node[:6],
                    "degree": deg, "type": ntype
                })
            for src in visited:
                for tgt in graph.get(src, []):
                    if tgt in visited:
                        graph_edges.append({"source": src, "target": tgt})

    return {
        "cumulative": cumulative,
        "top_contigs": {
            "labels": [str(i + 1) for i in range(top_n)],
            "values": sorted_lengths[:top_n],
        },
        "contig_distribution": {
            "labels": bin_labels,
            "values": bin_counts,
        },
        "kmer_frequency": {
            "labels": kmer_labels,
            "values": kmer_values,
        },
        "edge_coverage": {
            "labels": ec_labels,
            "values": ec_values,
        },
        "node_degrees": {
            "labels": deg_labels,
            "values": deg_values,
        },
        "graph_preview": {
            "nodes": graph_nodes,
            "edges": graph_edges,
        },
        "summary": {
            "graph_nodes": len(graph) if graph else 0,
            "graph_edges": sum(len(v) for v in graph.values()) if graph else 0,
            "branch_count": branch_count,
        },
        "plot_url": out_path,
    }


# ЗБЕРЕЖЕННЯ КОНТИГІВ

def save_contigs(contigs, output_dir="."):
    out_path = os.path.join(output_dir, "contigs.fasta")
    with open(out_path, "w", encoding="utf-8") as f:
        for i, contig in enumerate(contigs):
            f.write(f">contig_{i+1} length={len(contig)}\n")
            for j in range(0, len(contig), 70):
                f.write(contig[j:j + 70] + "\n")
    print(f"  Контиги збережено: {out_path}")
    return out_path

# ГОЛОВНА ФУНКЦІЯ

def run_de_bruijn(reads, output_dir=".", k=31, min_contig_length=200,
                  min_count=2):
    print("\n" + "=" * 55)
    print("  ЗБІРКА ГЕНОМУ: ГРАФ ДЕ БРЮЙНА")
    print("=" * 55)

    if not reads:
        print("  Помилка: немає рідів для збірки!")
        return [], {}

    print("\n[1/4] Будуємо граф де Брюйна...")
    graph, edge_count, kmer_counts = build_de_bruijn_graph(reads, k, min_count)

    if not graph:
        print("  Граф порожній — спробуй зменшити k")
        return [], {}

    print("\n[2/4] Збираємо контиги...")
    contigs, in_degree, out_degree = assemble_contigs(
        graph, edge_count, min_contig_length)

    if not contigs:
        print("  Контигів не знайдено — спробуй зменшити min_contig_length")
        return [], {}

    stats = assembly_statistics(contigs)
    print(f"  Знайдено контигів (≥{min_contig_length}bp): {stats['num_contigs']:,}")
    print(f"  Загальна довжина: {stats['total_length']:,} bp")
    print(f"  Найдовший контиг: {stats['max_contig']:,} bp")
    print(f"  N50: {stats['n50']:,} bp")

    print("\n[3/4] Зберігаємо результати...")
    save_contigs(contigs, output_dir)

    print("\n[4/4] Будуємо графіки...")
    plot_assembly_results(
        contigs, stats, output_dir,
        kmer_counts=kmer_counts,
        edge_count=edge_count,
        in_degree=in_degree,
        out_degree=out_degree,
        graph=graph,
        min_count=min_count,
    )

    print("\n" + "=" * 55)
    print("  Збірка завершена!")
    print("=" * 55)

    return contigs, stats