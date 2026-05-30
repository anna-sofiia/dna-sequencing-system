const csrfToken = document.cookie.match(/csrftoken=([^;]+)/)?.[1] || '';

let currentTaskId = null;
let pollingInterval = null;
let compareDashboard = null;
let compareCharts = {};
let modalChart = null;

let bubblePositions = [];
let genomeLength = 0;

function formatNum(value) {
    return value == null ? '—' : Number(value).toLocaleString('uk-UA');
}

function destroyCharts(map) {
    Object.values(map).forEach(chart => chart && chart.destroy());
    return {};
}

const chartColors = {
    blue: '#2f6df6',
    blueSoft: 'rgba(47, 109, 246, 0.12)',
    blueMedium: 'rgba(47, 109, 246, 0.58)',

    teal: '#14b8a6',
    tealSoft: 'rgba(20, 184, 166, 0.12)',
    tealMedium: 'rgba(20, 184, 166, 0.58)',

    green: '#22c55e',
    greenSoft: 'rgba(34, 197, 94, 0.13)',

    gray: '#94a3b8',
    grid: 'rgba(148, 163, 184, 0.13)'
};

function chartTooltipOptions() {
    return {
        backgroundColor: '#0f172a',
        titleColor: '#ffffff',
        bodyColor: '#e2e8f0',
        padding: 12,
        cornerRadius: 10
    };
}

/* LOLLIPOP */

const lollipopPlugin = {
    id: 'lollipopDraw',
    afterDatasetsDraw(chart) {
        const { ctx, scales: { x, y } } = chart;
        const data = chart.data.datasets[0].data;
        const maxValue = Math.max(...data, 1);

        data.forEach((value, index) => {
            if (!value) return;

            const xPosition = x.getPixelForValue(index);
            const yPosition = y.getPixelForValue(value);
            const yZero = y.getPixelForValue(0);
            const intensity = value / maxValue;

            const color = intensity > 0.66
                ? 'rgba(47, 109, 246, 0.86)'
                : intensity > 0.33
                    ? 'rgba(20, 184, 166, 0.76)'
                    : 'rgba(99, 167, 255, 0.66)';

            ctx.save();

            ctx.beginPath();
            ctx.moveTo(xPosition, yZero);
            ctx.lineTo(xPosition, yPosition);
            ctx.strokeStyle = color;
            ctx.lineWidth = 2;
            ctx.stroke();

            ctx.beginPath();
            ctx.arc(xPosition, yPosition, 7, 0, Math.PI * 2);
            ctx.fillStyle = color;
            ctx.fill();
            ctx.strokeStyle = '#ffffff';
            ctx.lineWidth = 1.5;
            ctx.stroke();

            ctx.restore();
        });
    }
};

function makeLollipopChart(canvasId, labels, values, binSize) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return null;

    return new Chart(canvas, {
        type: 'bar',
        plugins: [lollipopPlugin],
        data: {
            labels,
            datasets: [{
                data: values,
                backgroundColor: 'transparent',
                borderWidth: 0
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            plugins: {
                legend: { display: false },
                tooltip: {
                    ...chartTooltipOptions(),
                    callbacks: {
                        title: items => {
                            const index = items[0].dataIndex;
                            return `${Math.round(index * binSize / 1000)}k – ${Math.round((index + 1) * binSize / 1000)}k bp`;
                        },
                        label: context => `SNP: ${context.raw}`
                    }
                }
            },
            scales: {
                x: {
                    grid: { display: false },
                    ticks: {
                        color: '#64748b',
                        maxTicksLimit: 10,
                        font: { size: 11 }
                    }
                },
                y: {
                    beginAtZero: true,
                    grid: { color: chartColors.grid },
                    ticks: {
                        color: '#64748b',
                        stepSize: 1,
                        font: { size: 11 }
                    },
                    title: {
                        display: true,
                        text: 'SNP',
                        color: '#475569',
                        font: {
                            size: 11,
                            weight: '700'
                        }
                    }
                }
            }
        }
    });
}

/* BUBBLE */

function clusterPositions(positions, minPosition, maxPosition) {
    const visiblePositions = positions.filter(position => position >= minPosition && position <= maxPosition);

    if (!visiblePositions.length) return [];

    const windowSize = Math.max(1, maxPosition - minPosition);
    const clusterSize = Math.max(3000, windowSize / 42);
    const clusters = {};

    visiblePositions.forEach(position => {
        const key = Math.floor(position / clusterSize);

        if (!clusters[key]) {
            clusters[key] = {
                sum: 0,
                count: 0
            };
        }

        clusters[key].sum += position;
        clusters[key].count++;
    });

    const clusterValues = Object.values(clusters);
    const maxCount = Math.max(...clusterValues.map(cluster => cluster.count), 1);

    return clusterValues.map(cluster => {
        const x = Math.round(cluster.sum / cluster.count);
        const normalized = cluster.count / maxCount;

        return {
            x,
            y: 1 + ((x % 97) / 97 - 0.5) * 0.32,
            r: Math.max(5, Math.round(5 + normalized * 18)),
            count: cluster.count
        };
    });
}

function makeBubbleChart(canvasId, positions, minPosition, maxPosition) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return null;

    return new Chart(canvas, {
        type: 'bubble',
        data: {
            datasets: [{
                data: clusterPositions(positions, minPosition, maxPosition),
                backgroundColor: chartColors.blueMedium,
                borderColor: chartColors.blue,
                borderWidth: 1.5,
                hoverBackgroundColor: chartColors.tealMedium,
                hoverBorderColor: chartColors.teal
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            plugins: {
                legend: { display: false },
                tooltip: {
                    ...chartTooltipOptions(),
                    callbacks: {
                        label: context => `${formatNum(context.raw.x)} bp · ${context.raw.count} SNP поруч`
                    }
                }
            },
            scales: {
                x: {
                    type: 'linear',
                    min: minPosition,
                    max: maxPosition,
                    grid: { color: chartColors.grid },
                    ticks: {
                        color: '#64748b',
                        maxTicksLimit: 8,
                        callback: value => value >= 1000 ? Math.round(value / 1000) + 'k' : value,
                        font: { size: 11 }
                    }
                },
                y: {
                    display: false,
                    min: 0,
                    max: 2
                }
            },
            layout: {
                padding: {
                    top: 24,
                    bottom: 8
                }
            }
        }
    });
}

function updateBubbleChart(chart, positions, minPosition, maxPosition) {
    if (!chart) return;

    chart.data.datasets[0].data = clusterPositions(positions, minPosition, maxPosition);
    chart.options.scales.x.min = minPosition;
    chart.options.scales.x.max = maxPosition;
    chart.update('none');
}

function setupBubbleRangeControls(options) {
    const zoomInput = document.getElementById(options.zoomId);
    const panInput = document.getElementById(options.panId);
    const label = document.getElementById(options.labelId);

    if (!zoomInput || !panInput || !label) return;

    function update() {
        const zoom = parseInt(zoomInput.value, 10) || 1;
        const windowSize = Math.max(1, Math.round(genomeLength / zoom));
        const maxPan = Math.max(0, genomeLength - windowSize);

        if (zoom > 1) {
            panInput.disabled = false;
            panInput.max = String(maxPan);

            if ((parseInt(panInput.value, 10) || 0) > maxPan) {
                panInput.value = String(maxPan);
            }
        } else {
            panInput.disabled = true;
            panInput.value = '0';
        }

        const minPosition = parseInt(panInput.value, 10) || 0;
        const maxPosition = Math.min(genomeLength, minPosition + windowSize);

        label.textContent = zoom === 1
            ? 'весь геном'
            : `${Math.round(minPosition / 1000)}k – ${Math.round(maxPosition / 1000)}k bp`;

        updateBubbleChart(options.chartGetter(), bubblePositions, minPosition, maxPosition);
    }

    zoomInput.addEventListener('input', update);
    panInput.addEventListener('input', update);

    zoomInput.value = '1';
    panInput.value = '0';

    update();
}

/* DOUGHNUT */

function makeDoughnutChart(canvasId, labels, values) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return null;

    return new Chart(canvas, {
        type: 'doughnut',
        data: {
            labels,
            datasets: [{
                data: values,
                backgroundColor: [
                    'rgba(47, 109, 246, 0.70)',
                    'rgba(20, 184, 166, 0.70)',
                    'rgba(34, 197, 94, 0.58)',
                    'rgba(99, 167, 255, 0.60)',
                    'rgba(148, 163, 184, 0.52)'
                ],
                borderWidth: 3,
                borderColor: '#ffffff',
                hoverOffset: 8
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: true,
            aspectRatio: 1,
            cutout: '62%',
            plugins: {
                legend: {
                    position: 'bottom',
                    labels: {
                        color: '#475569',
                        boxWidth: 18,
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
                        label: context => context.label + ': ' + formatNum(context.raw) + ' SNP'
                    }
                }
            }
        }
    });
}

/* DASHBOARD */

function renderCompareDashboard(data) {
    if (!data) return;

    compareDashboard = data;
    compareCharts = destroyCharts(compareCharts);

    bubblePositions = data.bubble_positions || [];
    genomeLength = data.genome_length || 0;

    compareCharts.snpBreakdown = makeDoughnutChart(
        'snpBreakdownChart',
        data.snp_breakdown.labels,
        data.snp_breakdown.values
    );

    compareCharts.lollipopDensity = makeLollipopChart(
        'lollipopDensityChart',
        data.lollipop_density.labels,
        data.lollipop_density.values,
        data.lollipop_density.bin_size
    );

    if (data.total_snps > data.bubble_positions.length) {
        const hint = document.getElementById('bubble-hint');

        if (hint) {
            hint.textContent =
                `Показано ${data.bubble_positions.length.toLocaleString('uk-UA')} з ${data.total_snps.toLocaleString('uk-UA')} мутацій. Більша бульбашка = більше SNP поруч. Детальний зум доступний у повноекранному режимі.`;
        }
    }

    compareCharts.bubble = makeBubbleChart('bubbleChart', bubblePositions, 0, genomeLength);
}

/* MODAL */

const modalMeta = {
    snpBreakdown: [
        'Типи мутацій',
        'Співвідношення різних типів SNP-відмінностей між послідовностями.'
    ],
    lollipopDensity: [
        'Щільність мутацій по геному',
        'Лоліплот показує кількість SNP у вікнах вздовж геному. Найвищі точки відповідають ділянкам із більшою концентрацією мутацій.'
    ],
    bubblePositions: [
        'Позиції мутацій на геномі',
        'Кожна бульбашка відповідає групі близько розташованих SNP. Для детального перегляду використайте повзунок.'
    ]
};

function openModal(type) {
    if (!compareDashboard) return;

    const modal = document.getElementById('chartModal');
    const area = document.getElementById('modalChartArea');
    const titleElement = document.getElementById('modalChartTitle');
    const descriptionElement = document.getElementById('modalChartDescription');

    if (!modal || !area || !titleElement || !descriptionElement) return;

    const [title, description] = modalMeta[type] || ['', ''];

    titleElement.textContent = title;
    descriptionElement.textContent = description;

    area.innerHTML = '';
    area.className = 'modal-chart-area';

    if (modalChart) {
        modalChart.destroy();
        modalChart = null;
    }

    const data = compareDashboard;

    if (type === 'snpBreakdown') {
        area.innerHTML = `
            <div class="modal-doughnut-wrap">
                <canvas id="modalCanvas"></canvas>
            </div>
        `;

        modal.classList.add('active');

        modalChart = makeDoughnutChart(
            'modalCanvas',
            data.snp_breakdown.labels,
            data.snp_breakdown.values
        );

        return;
    }

    if (type === 'lollipopDensity') {
        area.innerHTML = `
            <div class="modal-chart-canvas-wrap">
                <canvas id="modalCanvas"></canvas>
            </div>
        `;

        modal.classList.add('active');

        modalChart = makeLollipopChart(
            'modalCanvas',
            data.lollipop_density.labels,
            data.lollipop_density.values,
            data.lollipop_density.bin_size
        );

        return;
    }

    if (type === 'bubblePositions') {
        area.innerHTML = `
            <div class="modal-chart-canvas-wrap">
                <canvas id="modalCanvas"></canvas>
            </div>

            <div class="modal-range-panel">
                <span class="modal-range-title">Зум:</span>
                <input type="range" id="modal-zoom-sl" min="1" max="10" value="1" step="1">
                <input type="range" id="modal-pan-sl" min="0" max="100" value="0" step="1" disabled>
                <span class="modal-range-info" id="modal-range-lbl">весь геном</span>
            </div>
        `;

        modal.classList.add('active');

        modalChart = makeBubbleChart('modalCanvas', bubblePositions, 0, genomeLength);

        setupBubbleRangeControls({
            zoomId: 'modal-zoom-sl',
            panId: 'modal-pan-sl',
            labelId: 'modal-range-lbl',
            chartGetter: () => modalChart
        });
    }
}

function closeModal() {
    const modal = document.getElementById('chartModal');

    if (modal) {
        modal.classList.remove('active');
    }

    if (modalChart) {
        modalChart.destroy();
        modalChart = null;
    }
}

document.addEventListener('keydown', event => {
    if (event.key === 'Escape') {
        closeModal();
    }
});

/* FORM */

function setRefSource(source) {
    document.getElementById('reference_source').value = source;
    document.getElementById('ref-file-block').style.display = source === 'file' ? 'block' : 'none';
    document.getElementById('ref-ncbi-block').style.display = source === 'ncbi' ? 'block' : 'none';
    document.getElementById('btn-src-file').classList.toggle('secondary-button', source !== 'file');
    document.getElementById('btn-src-ncbi').classList.toggle('secondary-button', source !== 'ncbi');
    document.getElementById('file1').disabled = source !== 'file';
}

document.querySelectorAll('.upload-drop input[type="file"]').forEach(input => {
    input.addEventListener('change', function () {
        const drop = this.closest('.upload-drop');
        const fileName = drop.querySelector('.upload-drop-filename');

        if (this.files?.[0]) {
            fileName.textContent = this.files[0].name;
            drop.classList.add('has-file');
        } else {
            fileName.textContent = '';
            drop.classList.remove('has-file');
        }
    });
});

/* PROGRESS */

const stepMap = {
    started: null,
    parsing: 'step-parsing',
    coverage: 'step-coverage',
    consensus: 'step-consensus',
    snp: 'step-snp',
    plots: 'step-plots',
    done: null,
    error: null
};

const stepOrder = [
    'step-parsing',
    'step-coverage',
    'step-consensus',
    'step-snp',
    'step-plots'
];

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

/* RESULTS */

function showResults(result) {
    const badge = document.getElementById('mode-badge');

    if (result.mode === 'genome') {
        badge.textContent = 'Режим: геном vs геном';
        badge.className = 'mode-badge mode-genome';
        document.getElementById('label-contigs').textContent = 'Геномів';
        document.getElementById('label-mapped').textContent = 'Порівняно';
    } else {
        badge.textContent = 'Режим: контиги vs референс';
        badge.className = 'mode-badge mode-contigs';
        document.getElementById('label-contigs').textContent = 'Контигів';
        document.getElementById('label-mapped').textContent = 'Зіставлено';

        if (result.consensus_url) {
            document.getElementById('consensus-card').style.display = 'block';
            document.getElementById('r-consensus-url').href = result.consensus_url;
        }
    }

    const pct = result.similarity;

    document.getElementById('sim-val').textContent = pct + '%';
    document.getElementById('sim-bar').style.width = pct + '%';

    const note = pct >= 99 ? 'Послідовності майже ідентичні'
        : pct >= 90 ? 'Висока схожість'
            : pct >= 70 ? 'Помірна схожість'
                : 'Значна дивергенція між послідовностями';

    document.getElementById('sim-note').textContent =
        'Покриття: ' + result.coverage_pct + '% · ' + note;

    document.getElementById('r-ref-length').textContent = result.reference_length.toLocaleString('uk-UA') + ' bp';
    document.getElementById('r-num-contigs').textContent = result.num_contigs.toLocaleString('uk-UA');
    document.getElementById('r-mapped').textContent = result.mapped_contigs.toLocaleString('uk-UA');
    document.getElementById('r-coverage').textContent = result.coverage_pct + '%';
    document.getElementById('r-snps').textContent = result.num_snps.toLocaleString('uk-UA');
    document.getElementById('r-snps-url').href = result.snps_url;

    renderCompareDashboard(result.compare_dashboard);

    stepOrder.forEach(stepId => {
        const element = document.getElementById(stepId);

        element.classList.remove('active', 'error');
        element.classList.add('done');
        element.querySelector('.step-icon').innerHTML = '✓';
    });

    document.getElementById('progress-bar').style.width = '100%';
    document.getElementById('progress-pct').textContent = '100%';
    document.getElementById('current-message').textContent = '✓ Порівняння завершено!';

    document.getElementById('btn-alignment-viewer').href =
        '/alignment-viewer/?task_id=' + currentTaskId;

    document.getElementById('btn-alignment-viewer').style.display = 'inline-flex';
    document.getElementById('results-section').style.display = 'block';
    document.getElementById('results-section').scrollIntoView({ behavior: 'smooth' });
}

function showCompareError(message) {
    const errorSection = document.getElementById('error-section');

    errorSection.innerHTML = `
        <div style="font-size:22px;font-weight:950;margin-bottom:10px;">${message}</div>
        <div style="font-size:14px;color:#7f1d1d;margin-bottom:18px;">
            Перевірте формат файлів, accession номер або спробуйте інший FASTA-файл.
        </div>
        <div style="display:flex;gap:12px;flex-wrap:wrap;">
            <button type="button" class="card-button" onclick="backToForm()">← Повернутися до форми</button>
            <a href="${window.COMPARE_CONFIG.comparePageUrl}" class="card-button secondary-button">Очистити сторінку</a>
            <a href="${window.COMPARE_CONFIG.homePageUrl}" class="card-button secondary-button">На головну</a>
        </div>
    `;

    errorSection.style.display = 'block';
}

function backToForm() {
    if (pollingInterval) clearInterval(pollingInterval);

    ['progress-section', 'results-section', 'error-section'].forEach(id => {
        document.getElementById(id).style.display = 'none';
    });

    document.getElementById('form-section').style.display = 'block';
    document.getElementById('form-section').scrollIntoView({ behavior: 'smooth' });
}

function startPolling(taskId) {
    pollingInterval = setInterval(async () => {
        try {
            const data = await fetch('/api/compare/status/?task_id=' + taskId)
                .then(response => response.json());

            updateProgress(data);

            if (data.done) {
                clearInterval(pollingInterval);

                if (data.error) {
                    showCompareError(data.error);
                } else {
                    showResults(data.result);
                }
            }
        } catch (error) {
            clearInterval(pollingInterval);
            showCompareError("Помилка з'єднання з сервером.");
        }
    }, 2000);
}

document.getElementById('compare-form').addEventListener('submit', async function (event) {
    event.preventDefault();

    document.getElementById('form-section').style.display = 'none';
    document.getElementById('progress-section').style.display = 'block';
    document.getElementById('error-section').style.display = 'none';
    document.getElementById('results-section').style.display = 'none';

    try {
        const data = await fetch(window.COMPARE_CONFIG.compareStartUrl, {
            method: 'POST',
            headers: {
                'X-CSRFToken': csrfToken
            },
            body: new FormData(this)
        }).then(response => response.json());

        if (data.error) {
            document.getElementById('form-section').style.display = 'block';
            document.getElementById('progress-section').style.display = 'none';
            showCompareError(data.error);
            return;
        }

        currentTaskId = data.task_id;
        startPolling(data.task_id);
    } catch (error) {
        document.getElementById('form-section').style.display = 'block';
        document.getElementById('progress-section').style.display = 'none';
        showCompareError('Не вдалось підключитись до сервера.');
    }
});

setRefSource('file');