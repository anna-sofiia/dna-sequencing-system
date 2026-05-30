const DNA_COLORS = {
    navy: "#0F172A",

    blueDark: "#1D4ED8",
    blue: "#2F6DF6",
    blueSoft: "rgba(47, 109, 246, 0.10)",
    blueMedium: "rgba(47, 109, 246, 0.58)",

    teal: "#14B8A6",
    tealSoft: "rgba(20, 184, 166, 0.10)",
    tealMedium: "rgba(20, 184, 166, 0.56)",

    cyan: "#63A7FF",
    cyanSoft: "rgba(99, 167, 255, 0.10)",

    slate: "#94A3B8",
    slateSoft: "rgba(148, 163, 184, 0.14)",

    grid: "rgba(148, 163, 184, 0.13)"
};

const CHART_PALETTE = [
    "rgba(47, 109, 246, 0.68)",
    "rgba(20, 184, 166, 0.64)",
    "rgba(99, 167, 255, 0.56)",
    "rgba(148, 163, 184, 0.44)"
];

const fastqInput = document.getElementById('fastq-file-input');

if (fastqInput) {
    fastqInput.addEventListener('change', function () {
        const fileName = document.getElementById('fastq-file-name');
        const fileZone = this.closest('.file-zone');

        if (this.files && this.files.length > 0) {
            fileName.textContent = this.files[0].name;
            fileZone?.classList.add('has-file');
        } else {
            fileName.textContent = 'Файл ще не вибрано';
            fileZone?.classList.remove('has-file');
        }
    });
}

const refFileInput = document.getElementById('ref-file-input');
const refFileName = document.getElementById('ref-file-name');

if (refFileInput && refFileName) {
    refFileInput.addEventListener('change', function () {
        const wrapper = this.closest('.custom-file-upload');

        if (this.files && this.files.length > 0) {
            refFileName.textContent = this.files[0].name;
            wrapper?.classList.add('has-file');
        } else {
            refFileName.textContent = 'Файл не вибрано';
            wrapper?.classList.remove('has-file');
        }
    });
}

const csrfToken = document.cookie.match(/csrftoken=([^;]+)/)?.[1] || '';

let currentTaskId = null;
let pollingInterval = null;
let refPollingInterval = null;

let filterDashboard = null;
let assemblyDashboard = null;
let filterCharts = {};
let assemblyCharts = {};
let modalChart = null;

function formatNumber(value) {
    if (value === null || value === undefined) return '—';
    return Number(value).toLocaleString('uk-UA');
}

function destroyCharts(map) {
    Object.values(map).forEach(chart => chart && chart.destroy());
    return {};
}

function chartTooltipOptions() {
    return {
        backgroundColor: "#0f172a",
        titleColor: "#ffffff",
        bodyColor: "#e2e8f0",
        padding: 12,
        cornerRadius: 10
    };
}

function baseScales(xTitle = '', yTitle = '') {
    return {
        x: {
            grid: {
                color: DNA_COLORS.grid
            },
            title: {
                display: !!xTitle,
                text: xTitle,
                color: "#475569",
                font: {
                    size: 12,
                    weight: "700"
                }
            },
            ticks: {
                color: "#64748b",
                maxTicksLimit: 9,
                callback: value => formatNumber(value),
                font: {
                    size: 11
                }
            }
        },
        y: {
            beginAtZero: true,
            grid: {
                color: DNA_COLORS.grid
            },
            title: {
                display: !!yTitle,
                text: yTitle,
                color: "#475569",
                font: {
                    size: 12,
                    weight: "700"
                }
            },
            ticks: {
                color: "#64748b",
                callback: value => formatNumber(value),
                font: {
                    size: 11
                }
            }
        }
    };
}

function makeLineChart(canvasId, datasets, xTitle = '', yTitle = '', xLinear = false) {
    const ctx = document.getElementById(canvasId);
    if (!ctx) return null;

    const preparedDatasets = datasets.map(dataset => {
        const dataLength = Array.isArray(dataset.data) ? dataset.data.length : 0;

        return {
            ...dataset,
            pointRadius: dataLength <= 2 ? 4 : 0,
            pointHoverRadius: 5,
            pointBackgroundColor: dataset.borderColor,
            pointBorderColor: "#ffffff",
            pointBorderWidth: dataLength <= 2 ? 2 : 0,
            showLine: dataLength > 1
        };
    });

    const scales = baseScales(xTitle, yTitle);

    if (xLinear) {
        scales.x.type = 'linear';
    }

    return new Chart(ctx, {
        type: 'line',
        data: {
            datasets: preparedDatasets
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            interaction: {
                mode: 'index',
                intersect: false
            },
            plugins: {
                legend: {
                    display: true,
                    labels: {
                        color: "#475569",
                        boxWidth: 14,
                        boxHeight: 10,
                        padding: 14,
                        font: {
                            size: 12,
                            weight: "700"
                        }
                    }
                },
                tooltip: {
                    ...chartTooltipOptions(),
                    callbacks: {
                        label: context => {
                            const label = context.dataset.label || '';
                            return label + ': ' + formatNumber(context.parsed.y);
                        }
                    }
                }
            },
            scales
        }
    });
}

function makeBarChart(canvasId, labels, values, label, color = DNA_COLORS.blueMedium, yTitle = '') {
    const ctx = document.getElementById(canvasId);
    if (!ctx) return null;

    const safeLabels = labels?.length ? labels : ['Немає даних'];
    const safeValues = values?.length ? values : [0];

    return new Chart(ctx, {
        type: 'bar',
        data: {
            labels: safeLabels,
            datasets: [{
                label,
                data: safeValues,
                borderRadius: 9,
                backgroundColor: color,
                borderColor: color,
                borderWidth: 1,
                maxBarThickness: 42,
                categoryPercentage: 0.7,
                barPercentage: 0.78
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            interaction: {
                mode: 'index',
                intersect: false
            },
            plugins: {
                legend: {
                    display: true,
                    labels: {
                        color: "#475569",
                        boxWidth: 14,
                        boxHeight: 10,
                        padding: 14,
                        font: {
                            size: 12,
                            weight: "700"
                        }
                    }
                },
                tooltip: {
                    ...chartTooltipOptions(),
                    callbacks: {
                        label: context => {
                            const labelText = context.dataset.label || '';
                            return labelText + ': ' + formatNumber(context.parsed.y);
                        }
                    }
                }
            },
            scales: baseScales('', yTitle)
        }
    });
}

function makeDoughnutChart(canvasId, labels, values, colors = CHART_PALETTE) {
    const ctx = document.getElementById(canvasId);
    if (!ctx) return null;

    return new Chart(ctx, {
        type: 'doughnut',
        data: {
            labels,
            datasets: [{
                data: values,
                backgroundColor: colors,
                borderWidth: 3,
                borderColor: '#ffffff',
                hoverOffset: 6
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: true,
            aspectRatio: 1,
            cutout: '64%',
            plugins: {
                legend: {
                    position: 'bottom',
                    labels: {
                        color: '#475569',
                        boxWidth: 16,
                        padding: 14,
                        font: {
                            size: 12,
                            weight: '700'
                        }
                    }
                },
                tooltip: {
                    ...chartTooltipOptions(),
                    callbacks: {
                        label: context => {
                            return context.label + ': ' + formatNumber(context.raw) + ' рідів';
                        }
                    }
                }
            }
        }
    });
}

function makeLengthDistributionChart(canvasId, beforeLabels, beforeValues, afterLabels, afterValues) {
    const ctx = document.getElementById(canvasId);
    if (!ctx) return null;

    const bins = [
        { label: '≤50 bp', min: 0, max: 50 },
        { label: '51–100 bp', min: 51, max: 100 },
        { label: '101–140 bp', min: 101, max: 140 },
        { label: '141–150 bp', min: 141, max: 150 },
        { label: '151 bp', min: 151, max: 151 },
        { label: '>151 bp', min: 152, max: Infinity }
    ];

    function fillBins(labels, values) {
        const result = bins.map(() => 0);

        (labels || []).forEach((label, index) => {
            const length = Number(label);
            const count = Number(values?.[index] || 0);

            const binIndex = bins.findIndex(bin => length >= bin.min && length <= bin.max);

            if (binIndex !== -1) {
                result[binIndex] += count;
            }
        });

        return result;
    }

    const beforeData = fillBins(beforeLabels, beforeValues);
    const afterData = fillBins(afterLabels, afterValues);

    const maxValue = Math.max(...beforeData, ...afterData, 1);

    return new Chart(ctx, {
        type: 'bar',
        data: {
            labels: bins.map(bin => bin.label),
            datasets: [
                {
                    label: 'До фільтрації',
                    data: beforeData,
                    backgroundColor: 'rgba(47, 109, 246, 0.54)',
                    borderColor: '#2f6df6',
                    borderWidth: 1,
                    borderRadius: 10,
                    maxBarThickness: 42
                },
                {
                    label: 'Після фільтрації',
                    data: afterData,
                    backgroundColor: 'rgba(20, 184, 166, 0.54)',
                    borderColor: '#14b8a6',
                    borderWidth: 1,
                    borderRadius: 10,
                    maxBarThickness: 42
                }
            ]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            plugins: {
                legend: {
                    position: 'top',
                    labels: {
                        color: '#475569',
                        boxWidth: 14,
                        boxHeight: 10,
                        padding: 16,
                        font: {
                            size: 12,
                            weight: '700'
                        }
                    }
                },
                tooltip: {
                    ...chartTooltipOptions(),
                    callbacks: {
                        title: items => `Діапазон: ${items[0].label}`,
                        label: context => {
                            return context.dataset.label + ': ' +
                                Number(context.raw).toLocaleString('uk-UA') + ' рідів';
                        }
                    }
                }
            },
            scales: {
                x: {
                    title: {
                        display: true,
                        text: 'Діапазон довжини рідів',
                        color: '#475569',
                        font: {
                            size: 12,
                            weight: '700'
                        }
                    },
                    grid: {
                        display: false
                    },
                    ticks: {
                        color: '#64748b',
                        font: {
                            size: 11,
                            weight: '700'
                        }
                    }
                },
                y: {
                    beginAtZero: true,
                    suggestedMax: maxValue * 1.12,
                    title: {
                        display: true,
                        text: 'Кількість рідів',
                        color: '#475569',
                        font: {
                            size: 12,
                            weight: '700'
                        }
                    },
                    grid: {
                        color: 'rgba(148, 163, 184, 0.13)'
                    },
                    ticks: {
                        color: '#64748b',
                        callback: value => Number(value).toLocaleString('uk-UA')
                    }
                }
            }
        }
    });
}

function drawGraphPreview(containerId, graphData, large = false) {
    const container = document.getElementById(containerId);
    if (!container) return;

    const nodes = graphData?.nodes || [];
    const edges = graphData?.edges || [];

    if (!nodes.length) {
        container.innerHTML = '<div style="display:grid;place-items:center;height:100%;color:#64748b;font-weight:800;">Немає даних для графу</div>';
        return;
    }

    const width = large ? 1060 : 900;
    const height = large ? 520 : 360;
    const centerX = width / 2;
    const centerY = height / 2;
    const radius = Math.min(width, height) * 0.35;

    const colorByType = {
        linear: DNA_COLORS.teal,
        branch: DNA_COLORS.blue,
        repeat: DNA_COLORS.cyan,
        dead_end: DNA_COLORS.slate
    };

    const positions = {};

    nodes.forEach((node, index) => {
        const angle = (2 * Math.PI * index / nodes.length) - Math.PI / 2;
        const offset = Math.min(38, (node.degree || 1) * 4);
        const localRadius = radius + ((index % 3) - 1) * offset;

        positions[node.id] = {
            x: centerX + localRadius * Math.cos(angle),
            y: centerY + localRadius * Math.sin(angle)
        };
    });

    const lines = edges.map(edge => {
        const a = positions[edge.source];
        const b = positions[edge.target];

        if (!a || !b) return '';

        return `
            <line x1="${a.x}" y1="${a.y}" x2="${b.x}" y2="${b.y}"
                  stroke="${DNA_COLORS.cyan}"
                  stroke-width="1.35"
                  opacity="0.62"
                  marker-end="url(#arrow)" />
        `;
    }).join('');

    const circles = nodes.map(node => {
        const position = positions[node.id];
        const size = Math.min(13, 6 + (node.degree || 1) * 1.1);

        const label = large
            ? `<text x="${position.x}" y="${position.y - size - 7}" text-anchor="middle" font-size="10" font-weight="800" fill="${DNA_COLORS.navy}">${node.label}</text>`
            : '';

        return `
            ${label}
            <circle cx="${position.x}" cy="${position.y}" r="${size}"
                    fill="${colorByType[node.type] || DNA_COLORS.blue}"
                    stroke="white"
                    stroke-width="2">
                <title>${node.id} | degree:${node.degree}</title>
            </circle>
        `;
    }).join('');

    container.innerHTML = `
        <svg viewBox="0 0 ${width} ${height}" role="img">
            <defs>
                <marker id="arrow" markerWidth="8" markerHeight="8" refX="7" refY="3" orient="auto" markerUnits="strokeWidth">
                    <path d="M0,0 L0,6 L7,3 z" fill="${DNA_COLORS.cyan}" opacity="0.75"/>
                </marker>
            </defs>
            <rect x="0" y="0" width="${width}" height="${height}" rx="22" fill="transparent"/>
            ${lines}
            ${circles}
        </svg>
    `;
}

function renderFilterDashboard(data) {
    if (!data) return;

    filterDashboard = data;
    filterCharts = destroyCharts(filterCharts);

    filterCharts.pie = makeDoughnutChart(
        'filterPieChart',
        data.pie.labels,
        data.pie.values,
        [
            "rgba(20, 184, 166, 0.66)",
            "rgba(47, 109, 246, 0.64)",
            "rgba(148, 163, 184, 0.48)"
        ]
    );

    filterCharts.qual = makeLineChart('filterQualChart', [
        {
            label: 'До фільтрації',
            data: data.qual_before.labels.map((x, i) => ({ x: +x, y: data.qual_before.values[i] })),
            parsing: false,
            borderColor: DNA_COLORS.blue,
            backgroundColor: DNA_COLORS.blueSoft,
            borderWidth: 2,
            pointRadius: 0,
            tension: 0.35,
            fill: true
        },
        {
            label: 'Після фільтрації',
            data: data.qual_after.labels.map((x, i) => ({ x: +x, y: data.qual_after.values[i] })),
            parsing: false,
            borderColor: DNA_COLORS.teal,
            backgroundColor: DNA_COLORS.tealSoft,
            borderWidth: 2,
            pointRadius: 0,
            tension: 0.35,
            fill: true
        }
    ], 'Phred score (Q)', 'Кількість рідів', true);

    filterCharts.len = makeLengthDistributionChart(
        'filterLenChart',
        data.len_before.labels,
        data.len_before.values,
        data.len_after.labels,
        data.len_after.values
    );
}

function renderAssemblyDashboard(data) {
    if (!data) return;

    assemblyDashboard = data;
    assemblyCharts = destroyCharts(assemblyCharts);

    const summary = data.summary || {};

    document.getElementById('s-graph-nodes').textContent = formatNumber(summary.graph_nodes);
    document.getElementById('s-graph-edges').textContent = formatNumber(summary.graph_edges);
    document.getElementById('s-branches').textContent = formatNumber(summary.branch_count);

    drawGraphPreview('graphPreview', data.graph_preview, false);

    assemblyCharts.cumulative = makeLineChart('cumulativeChart', [{
        label: 'Кумулятивна довжина (%)',
        data: data.cumulative || [],
        parsing: false,
        borderColor: DNA_COLORS.blue,
        backgroundColor: DNA_COLORS.blueSoft,
        borderWidth: 2.5,
        pointRadius: 0,
        tension: 0.28,
        fill: true
    }], 'Кількість контигів', 'Кумулятивна довжина (%)', true);

    const topLabels = data.top_contigs?.labels || [];
    const topValues = data.top_contigs?.values || [];

    assemblyCharts.topContigs = makeLineChart('topContigsChart', [{
        label: 'Довжина контигу, bp',
        data: topLabels.map((x, i) => ({ x: +x, y: topValues[i] })),
        parsing: false,
        borderColor: DNA_COLORS.cyan,
        backgroundColor: DNA_COLORS.cyanSoft,
        borderWidth: 2,
        pointRadius: 0,
        tension: 0.12,
        fill: true
    }], '№ контигу', 'bp', true);

    assemblyCharts.contigDist = makeBarChart(
        'contigDistChart',
        data.contig_distribution?.labels || [],
        data.contig_distribution?.values || [],
        'Кількість контигів',
        DNA_COLORS.tealMedium,
        'контиги'
    );

    assemblyCharts.edgeCov = makeBarChart(
        'edgeCovChart',
        data.edge_coverage?.labels || [],
        data.edge_coverage?.values || [],
        'Кількість ребер',
        DNA_COLORS.blueMedium,
        'ребра'
    );
}

const modalMeta = {
    filterPie: ['Розподіл рідів після фільтрації', 'Частки рідів, що пройшли або були відсіяні за різними критеріями.'],
    filterQual: ['Розподіл якості рідів (Phred)', 'Порівняння Q-score до і після фільтрації.'],
    filterLen: ['Розподіл довжин рідів', 'Порівняння розподілу довжин до і після фільтрації.'],
    graphPreview: ['Фрагмент графу де Брюйна', 'Компактний зв’язний фрагмент графу для пояснення структури збірки.'],
    cumulative: ['Кумулятивна довжина збірки', 'Крива показує, як збільшується сумарна довжина при додаванні контигів за спаданням.'],
    topContigs: ['TOP-500 контигів', 'Найдовші контиги показані за спаданням довжини.'],
    contigDist: ['Розподіл довжин контигів', 'Гістограма допомагає оцінити фрагментованість збірки.'],
    edgeCov: ['Покриття ребер графу', 'Скільки рідів підтримує ребра графу де Брюйна.']
};

function openChartModal(type) {
    const modal = document.getElementById('chartModal');
    const area = document.getElementById('modalChartArea');
    const [title, description] = modalMeta[type] || ['', ''];

    document.getElementById('modalChartTitle').textContent = title;
    document.getElementById('modalChartDescription').textContent = description;

    area.innerHTML = '';
    area.className = 'modal-chart-area';

    if (modalChart) {
        modalChart.destroy();
        modalChart = null;
    }

    if (type === 'graphPreview') {
        area.innerHTML = '<div class="graph-preview-wrap" id="modalGraphPreview"></div>';
        drawGraphPreview('modalGraphPreview', assemblyDashboard?.graph_preview, true);

   } else if (type === 'filterPie') {
    area.className = 'modal-chart-area doughnut-modal';
    area.innerHTML = `
        <div class="modal-donut-wrap">
            <canvas id="modalChartCanvas"></canvas>
        </div>
    `;

    if (filterDashboard) {
        modalChart = makeDoughnutChart(
            'modalChartCanvas',
            filterDashboard.pie.labels,
            filterDashboard.pie.values,
            [
                "rgba(20, 184, 166, 0.66)",
                "rgba(47, 109, 246, 0.64)",
                "rgba(148, 163, 184, 0.48)"
            ]
        );
    }

    } else if (type === 'filterLen') {
        area.innerHTML = '<canvas id="modalChartCanvas"></canvas>';

        if (filterDashboard) {
            modalChart = makeLengthDistributionChart(
                'modalChartCanvas',
                filterDashboard.len_before.labels,
                filterDashboard.len_before.values,
                filterDashboard.len_after.labels,
                filterDashboard.len_after.values
            );
        }

    } else {
        area.innerHTML = '<canvas id="modalChartCanvas"></canvas>';

        const filterData = filterDashboard;
        const assemblyData = assemblyDashboard;

        const modalChartsMap = {
            filterQual: () => filterData && makeLineChart('modalChartCanvas', [
                {
                    label: 'До фільтрації',
                    data: filterData.qual_before.labels.map((x, i) => ({ x: +x, y: filterData.qual_before.values[i] })),
                    parsing: false,
                    borderColor: DNA_COLORS.blue,
                    backgroundColor: DNA_COLORS.blueSoft,
                    borderWidth: 2,
                    pointRadius: 0,
                    tension: 0.35,
                    fill: true
                },
                {
                    label: 'Після фільтрації',
                    data: filterData.qual_after.labels.map((x, i) => ({ x: +x, y: filterData.qual_after.values[i] })),
                    parsing: false,
                    borderColor: DNA_COLORS.teal,
                    backgroundColor: DNA_COLORS.tealSoft,
                    borderWidth: 2,
                    pointRadius: 0,
                    tension: 0.35,
                    fill: true
                }
            ], 'Phred score (Q)', 'Кількість рідів', true),

            cumulative: () => assemblyData && makeLineChart('modalChartCanvas', [{
                label: 'Кумулятивна довжина (%)',
                data: assemblyData.cumulative || [],
                parsing: false,
                borderColor: DNA_COLORS.blue,
                backgroundColor: DNA_COLORS.blueSoft,
                borderWidth: 2.5,
                pointRadius: 0,
                tension: 0.28,
                fill: true
            }], 'Кількість контигів', 'Кумулятивна довжина (%)', true),

            topContigs: () => {
                const labels = assemblyData?.top_contigs?.labels || [];
                const values = assemblyData?.top_contigs?.values || [];

                return assemblyData && makeLineChart('modalChartCanvas', [{
                    label: 'Довжина контигу, bp',
                    data: labels.map((x, i) => ({ x: +x, y: values[i] })),
                    parsing: false,
                    borderColor: DNA_COLORS.cyan,
                    backgroundColor: DNA_COLORS.cyanSoft,
                    borderWidth: 2,
                    pointRadius: 0,
                    tension: 0.12,
                    fill: true
                }], '№ контигу', 'bp', true);
            },

            contigDist: () => assemblyData && makeBarChart(
                'modalChartCanvas',
                assemblyData.contig_distribution?.labels || [],
                assemblyData.contig_distribution?.values || [],
                'Кількість контигів',
                DNA_COLORS.tealMedium,
                'контиги'
            ),

            edgeCov: () => assemblyData && makeBarChart(
                'modalChartCanvas',
                assemblyData.edge_coverage?.labels || [],
                assemblyData.edge_coverage?.values || [],
                'Кількість ребер',
                DNA_COLORS.blueMedium,
                'ребра'
            )
        };

        modalChart = modalChartsMap[type]?.() || null;
    }

    modal.classList.add('active');
}

function closeChartModal() {
    document.getElementById('chartModal').classList.remove('active');

    if (modalChart) {
        modalChart.destroy();
        modalChart = null;
    }
}

document.addEventListener('keydown', event => {
    if (event.key === 'Escape') {
        closeChartModal();
    }
});

const stepMap = {
    started: null,
    parsing: 'step-parsing',
    filtering: 'step-filtering',
    graph: 'step-graph',
    contigs: 'step-contigs',
    done: null,
    error: null
};

const stepOrder = ['step-parsing', 'step-filtering', 'step-graph', 'step-contigs'];

function updateProgress(data) {
    document.getElementById('progress-bar').style.width = data.progress + '%';
    document.getElementById('progress-pct').textContent = data.progress + '%';
    document.getElementById('current-message').textContent = data.message || '';

    const activeStep = stepMap[data.step];
    let foundActive = false;

    stepOrder.forEach(stepId => {
        const element = document.getElementById(stepId);
        const icon = element.querySelector('.step-icon');

        element.classList.remove('active', 'done', 'error');

        if (data.step === 'error') {
            if (stepId === activeStep) {
                element.classList.add('error');
                icon.innerHTML = '✕';
            }
        } else if (stepId === activeStep) {
            element.classList.add('active');
            icon.innerHTML = '<div class="spinner"></div>';
            foundActive = true;
        } else if (!foundActive) {
            element.classList.add('done');
            icon.innerHTML = '✓';
        }
    });
}

function showResults(result) {
    document.getElementById('r-total-reads').textContent = result.total_reads.toLocaleString('uk-UA');
    document.getElementById('r-passed-reads').textContent = result.passed_reads.toLocaleString('uk-UA');
    document.getElementById('r-removed-reads').textContent = result.removed_reads.toLocaleString('uk-UA');
    document.getElementById('r-passed-pct').textContent = result.passed_pct + '%';
    document.getElementById('r-num-contigs').textContent = result.num_contigs.toLocaleString('uk-UA');
    document.getElementById('r-n50').textContent = result.n50.toLocaleString('uk-UA') + ' bp';
    document.getElementById('r-max-contig').textContent = result.max_contig.toLocaleString('uk-UA') + ' bp';
    document.getElementById('r-total-length').textContent = result.total_length.toLocaleString('uk-UA') + ' bp';
    document.getElementById('r-contigs-url').href = result.contigs_url;

    renderFilterDashboard(result.filter_dashboard);
    renderAssemblyDashboard(result.assembly_dashboard);

    stepOrder.forEach(stepId => {
        const element = document.getElementById(stepId);

        element.classList.remove('active', 'error');
        element.classList.add('done');
        element.querySelector('.step-icon').innerHTML = '✓';
    });

    document.getElementById('progress-bar').style.width = '100%';
    document.getElementById('progress-pct').textContent = '100%';
    document.getElementById('current-message').textContent = '✓ Збірку завершено!';
    document.getElementById('results-section').style.display = 'block';
    document.getElementById('results-section').scrollIntoView({ behavior: 'smooth' });
}

function startPolling(taskId) {
    pollingInterval = setInterval(async () => {
        try {
            const data = await fetch(`/api/assemble/status/?task_id=${taskId}`).then(response => response.json());

            updateProgress(data);

            if (data.done) {
                clearInterval(pollingInterval);

                if (data.error) {
                    document.getElementById('error-section').textContent = data.error;
                    document.getElementById('error-section').style.display = 'block';
                } else {
                    currentTaskId = taskId;
                    showResults(data.result);
                }
            }
        } catch (error) {
            clearInterval(pollingInterval);
            document.getElementById('error-section').textContent = "Помилка з'єднання з сервером.";
            document.getElementById('error-section').style.display = 'block';
        }
    }, 2000);
}

document.getElementById('assembly-form').addEventListener('submit', async function (event) {
    event.preventDefault();

    document.getElementById('form-section').style.display = 'none';
    document.getElementById('progress-section').style.display = 'block';
    document.getElementById('error-section').style.display = 'none';
    document.getElementById('results-section').style.display = 'none';

    try {
        const data = await fetch(window.DNA_CONFIG.assembleStartUrl, {
            method: 'POST',
            headers: {
                'X-CSRFToken': csrfToken
            },
            body: new FormData(this)
        }).then(response => response.json());

        if (data.error) {
            document.getElementById('form-section').style.display = 'block';
            document.getElementById('progress-section').style.display = 'none';
            document.getElementById('error-section').textContent = data.error;
            document.getElementById('error-section').style.display = 'block';
            return;
        }

        startPolling(data.task_id);

    } catch (error) {
        document.getElementById('form-section').style.display = 'block';
        document.getElementById('progress-section').style.display = 'none';
        document.getElementById('error-section').textContent = 'Не вдалось підключитись до сервера.';
        document.getElementById('error-section').style.display = 'block';
    }
});

function switchRefTab(source) {
    document.getElementById('ref-source').value = source;

    const referenceBlock = document.getElementById('reference-block');

    if (referenceBlock) {
        const buttons = referenceBlock.querySelectorAll('.tab-btn');

        buttons.forEach((button, index) => {
            const isActive =
                (index === 0 && source === 'file') ||
                (index === 1 && source === 'ncbi');

            button.classList.toggle('active', isActive);
        });
    }

    const filePanel = document.getElementById('ref-tab-file');
    const ncbiPanel = document.getElementById('ref-tab-ncbi');

    if (filePanel) {
        filePanel.classList.toggle('active', source === 'file');
    }

    if (ncbiPanel) {
        ncbiPanel.classList.toggle('active', source === 'ncbi');
    }
}

async function startReferenceAssembly() {
    if (!currentTaskId) {
        alert('Спочатку виконайте збірку контигів.');
        return;
    }

    const source = document.getElementById('ref-source').value;
    const formData = new FormData();

    formData.append('task_id', currentTaskId);
    formData.append('source', source);

    if (source === 'file') {
        const fileInput = document.getElementById('ref-file-input');

        if (!fileInput.files[0]) {
            alert('Оберіть FASTA файл референсу.');
            return;
        }

        formData.append('reference_file', fileInput.files[0]);

    } else {
        const accession = document.getElementById('ref-accession').value.trim();
        const email = document.getElementById('ref-email').value.trim();

        if (!accession || !email) {
            alert('Введіть accession номер та email.');
            return;
        }

        formData.append('ncbi_accession', accession);
        formData.append('ncbi_email', email);
    }

    document.getElementById('ref-submit-btn').disabled = true;
    document.getElementById('ref-progress-section').style.display = 'block';
    document.getElementById('ref-message').textContent = 'Запускаємо збірку за референсом...';
    document.getElementById('ref-progress-bar').style.width = '5%';

    try {
        const data = await fetch(window.DNA_CONFIG.referenceAssemblyStartUrl, {
            method: 'POST',
            headers: {
                'X-CSRFToken': csrfToken
            },
            body: formData
        }).then(response => response.json());

        if (data.error) {
            document.getElementById('ref-message').textContent = '❌ ' + data.error;
            document.getElementById('ref-submit-btn').disabled = false;
            return;
        }

        startRefPolling(data.task_id);

    } catch (error) {
        document.getElementById('ref-message').textContent = "❌ Помилка з'єднання.";
        document.getElementById('ref-submit-btn').disabled = false;
    }
}

function startRefPolling(taskId) {
    refPollingInterval = setInterval(async () => {
        try {
            const data = await fetch(`/api/reference-assembly/status/?task_id=${taskId}`).then(response => response.json());

            document.getElementById('ref-progress-bar').style.width = data.progress + '%';
            document.getElementById('ref-message').textContent = data.message || '';

            if (data.done) {
                clearInterval(refPollingInterval);
                document.getElementById('ref-submit-btn').disabled = false;

                if (data.error) {
                    document.getElementById('ref-message').textContent = '❌ ' + data.error;
                } else {
                    document.getElementById('ref-message').textContent = '✓ Послідовність зібрано!';
                    document.getElementById('r-consensus-url').href = data.result.consensus_url;
                    document.getElementById('consensus-card').style.display = 'block';
                    document.getElementById('reference-block').style.display = 'none';
                }
            }
        } catch (error) {
            clearInterval(refPollingInterval);
            document.getElementById('ref-message').textContent = "❌ Помилка з'єднання.";
        }
    }, 2000);
}