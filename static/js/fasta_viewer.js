document.addEventListener("DOMContentLoaded", function () {
    const searchInput = document.getElementById("sequenceSearch");
    const searchButton = document.getElementById("searchButton");
    const resetButton = document.getElementById("resetButton");
    const searchResult = document.getElementById("searchResult");
    const ntInfo = document.getElementById("ntInfo");
    const colorToggle = document.getElementById("colorToggle");
    const sequenceBox = document.getElementById("sequenceBox");

    const fileInput = document.querySelector('input[type="file"]');
    const selectedFileName = document.getElementById("selectedFileName");

    const sourceRadios = document.querySelectorAll('input[name="source_type"]');
    const fileSourceBlock = document.getElementById("fileSourceBlock");
    const ncbiSourceBlock = document.getElementById("ncbiSourceBlock");
    const fastaFileInput = document.querySelector('input[type="file"]');

    const fastaForm = document.querySelector(".fasta-upload-card form");
    const submitSequenceBtn = document.getElementById("submitSequenceBtn");

    let modalChart = null;
    let modalGcAtFullData = null;

    const chartColors = {
        donut: [
            "rgba(20, 184, 166, 0.72)",
            "rgba(47, 109, 246, 0.70)",
            "rgba(34, 197, 94, 0.66)",
            "rgba(99, 167, 255, 0.68)",
            "rgba(148, 163, 184, 0.58)"
        ],
        gcLine: "#2f6df6",
        gcFill: "rgba(47, 109, 246, 0.11)",
        atLine: "#14b8a6",
        atFill: "rgba(20, 184, 166, 0.10)",
        heatmapBase: "20, 184, 166"
    };

    if (colorToggle && sequenceBox) {
        sequenceBox.classList.toggle("color-mode", colorToggle.checked);

        colorToggle.addEventListener("change", function () {
            sequenceBox.classList.toggle("color-mode", this.checked);
        });
    }

    if (fileInput && selectedFileName) {
        fileInput.addEventListener("change", function () {
            selectedFileName.textContent = this.files.length
                ? this.files[0].name
                : "Файл ще не вибрано";
        });
    }

    function updateSourceMode() {
        if (!sourceRadios.length || !fileSourceBlock || !ncbiSourceBlock) return;

        const selected = document.querySelector('input[name="source_type"]:checked')?.value;

        if (selected === "file") {
            fileSourceBlock.style.display = "grid";
            ncbiSourceBlock.style.display = "none";

            if (fastaFileInput) {
                fastaFileInput.disabled = false;
            }
        } else {
            fileSourceBlock.style.display = "none";
            ncbiSourceBlock.style.display = "block";

            if (fastaFileInput) {
                fastaFileInput.disabled = true;
                fastaFileInput.required = false;
            }
        }
    }

    sourceRadios.forEach(function (radio) {
        radio.addEventListener("change", updateSourceMode);
    });

    updateSourceMode();

    if (fastaForm && submitSequenceBtn) {
        fastaForm.addEventListener("submit", function () {
            submitSequenceBtn.disabled = true;
            submitSequenceBtn.textContent = "Завантаження...";
            submitSequenceBtn.style.opacity = "0.72";
            submitSequenceBtn.style.cursor = "wait";
        });
    }

    function escapeHTML(text) {
        return String(text)
            .replace(/&/g, "&amp;")
            .replace(/</g, "&lt;")
            .replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;")
            .replace(/'/g, "&#039;");
    }

    function parseStartPosition(row) {
        const positionElement = row.querySelector(".position");
        if (!positionElement) return 1;

        const positionText = positionElement.textContent.trim();
        const startText = positionText.split("-")[0].trim();

        return parseInt(startText, 10) || 1;
    }

    function findHighlightIndexes(sequence, query) {
        const indexes = new Set();

        if (!query) return indexes;

        let start = 0;

        while (true) {
            const index = sequence.indexOf(query, start);

            if (index === -1) break;

            for (let i = index; i < index + query.length; i++) {
                indexes.add(i);
            }

            start = index + 1;
        }

        return indexes;
    }

    function nucleotideClass(nt) {
        const normalized = String(nt).toUpperCase();

        if (["A", "T", "G", "C", "N"].includes(normalized)) {
            return "nt-" + normalized;
        }

        return "nt-N";
    }

    function renderSequence(sequenceElement, sequence, startPosition, query = "") {
        const highlightIndexes = findHighlightIndexes(sequence, query);
        let html = "";

        for (let i = 0; i < sequence.length; i++) {
            const nt = sequence[i].toUpperCase();
            const position = startPosition + i;

            const cssClass = [
                "nt",
                nucleotideClass(nt),
                highlightIndexes.has(i) ? "highlighted" : ""
            ].join(" ").trim();

            html += `<span class="${cssClass}" data-pos="${position}" data-nt="${escapeHTML(nt)}" title="Position: ${position}; Nucleotide: ${escapeHTML(nt)}">${escapeHTML(nt)}</span>`;
        }

        sequenceElement.innerHTML = html;
    }

    function initSequenceViewer() {
        if (!searchInput || !searchButton || !resetButton || !sequenceBox) return;

        const rows = document.querySelectorAll(".sequence-row");

        rows.forEach(function (row) {
            const sequenceElement = row.querySelector(".dna-sequence");
            if (!sequenceElement) return;

            const originalSequence = sequenceElement.textContent.toUpperCase().replace(/\s/g, "").trim();
            const startPosition = parseStartPosition(row);

            sequenceElement.dataset.original = originalSequence;
            sequenceElement.dataset.start = String(startPosition);

            renderSequence(sequenceElement, originalSequence, startPosition);
        });

        sequenceBox.addEventListener("mouseover", function (event) {
            const target = event.target.closest(".nt");

            if (!target || !ntInfo) return;

            ntInfo.textContent =
                "Position: " + target.dataset.pos +
                " · Nucleotide: " + target.dataset.nt;
        });

        sequenceBox.addEventListener("mouseleave", function () {
            if (ntInfo) {
                ntInfo.textContent = "Наведіть на A/T/G/C";
            }
        });

        searchButton.addEventListener("click", function () {
            const query = searchInput.value.toUpperCase().replace(/\s/g, "").trim();

            let foundRows = 0;
            let totalMatches = 0;
            let firstFoundRow = null;

            rows.forEach(function (row) {
                const sequenceElement = row.querySelector(".dna-sequence");
                if (!sequenceElement) return;

                const originalSequence = sequenceElement.dataset.original || "";
                const startPosition = parseInt(sequenceElement.dataset.start, 10) || 1;

                if (query === "") {
                    row.style.display = "grid";
                    renderSequence(sequenceElement, originalSequence, startPosition);
                    return;
                }

                if (originalSequence.includes(query)) {
                    row.style.display = "grid";
                    foundRows++;

                    if (!firstFoundRow) {
                        firstFoundRow = row;
                    }

                    let start = 0;

                    while (true) {
                        const index = originalSequence.indexOf(query, start);

                        if (index === -1) break;

                        totalMatches++;
                        start = index + 1;
                    }

                    renderSequence(sequenceElement, originalSequence, startPosition, query);
                } else {
                    row.style.display = "none";
                }
            });

            if (query === "") {
                searchResult.innerHTML = "Введіть фрагмент для пошуку.";
                searchResult.className = "search-result warning";
                return;
            }

            if (totalMatches > 0) {
                searchResult.innerHTML =
                    "Знайдено збігів: <b>" + totalMatches +
                    "</b>. Рядків із збігами: <b>" + foundRows + "</b>.";

                searchResult.className = "search-result success";

                if (firstFoundRow) {
                    firstFoundRow.scrollIntoView({
                        behavior: "smooth",
                        block: "center"
                    });
                }
            } else {
                searchResult.innerHTML =
                    "Збігів для фрагмента <b>" + escapeHTML(query) + "</b> не знайдено.";

                searchResult.className = "search-result error";
            }
        });

        resetButton.addEventListener("click", function () {
            searchInput.value = "";

            rows.forEach(function (row) {
                const sequenceElement = row.querySelector(".dna-sequence");
                if (!sequenceElement) return;

                const originalSequence = sequenceElement.dataset.original || "";
                const startPosition = parseInt(sequenceElement.dataset.start, 10) || 1;

                row.style.display = "grid";
                renderSequence(sequenceElement, originalSequence, startPosition);
            });

            searchResult.innerHTML = "";
            searchResult.className = "search-result";
        });
    }

    function getDashboardData() {
        const element = document.getElementById("dashboard-data");

        if (!element) return null;

        try {
            const raw = JSON.parse(element.textContent);
            return typeof raw === "string" ? JSON.parse(raw) : raw;
        } catch (error) {
            console.error("Dashboard JSON parse error:", error);
            return null;
        }
    }

    const dashboardData = getDashboardData();

    function chartTooltipOptions() {
        return {
            backgroundColor: "#0f172a",
            titleColor: "#ffffff",
            bodyColor: "#e2e8f0",
            padding: 12,
            cornerRadius: 10
        };
    }

    function createCompositionChart(canvasId, isModal = false) {
        const canvas = document.getElementById(canvasId);

        if (!canvas || !dashboardData || !dashboardData.composition) return null;

        return new Chart(canvas, {
            type: "doughnut",
            data: {
                labels: dashboardData.composition.labels || [],
                datasets: [{
                    data: dashboardData.composition.values || [],
                    backgroundColor: chartColors.donut,
                    borderColor: "#ffffff",
                    borderWidth: 3,
                    hoverOffset: 8
                }]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                cutout: isModal ? "58%" : "64%",
                plugins: {
                    legend: {
                        position: "bottom",
                        labels: {
                            color: "#475569",
                            padding: 18,
                            font: {
                                size: isModal ? 14 : 12,
                                weight: "700"
                            }
                        }
                    },
                    tooltip: chartTooltipOptions()
                }
            }
        });
    }

    function gcAtChartOptions(isModal = false) {
        return {
            responsive: true,
            maintainAspectRatio: false,
            animation: false,
            plugins: {
                legend: {
                    labels: {
                        color: "#475569",
                        padding: 18,
                        boxWidth: 28,
                        boxHeight: 14,
                        font: {
                            size: isModal ? 15 : 13,
                            weight: "600",
                            family: "'Segoe UI', sans-serif"
                        }
                    }
                },
                tooltip: chartTooltipOptions()
            },
            scales: {
                x: {
                    title: {
                        display: isModal,
                        text: "Position (bp)",
                        color: "#475569"
                    },
                    ticks: {
                        color: "#64748b",
                        maxTicksLimit: isModal ? 14 : 8
                    },
                    grid: {
                        color: "rgba(148, 163, 184, 0.13)"
                    }
                },
                y: {
                    min: 0,
                    max: 100,
                    title: {
                        display: true,
                        text: "Content (%)",
                        color: "#475569"
                    },
                    ticks: {
                        color: "#64748b"
                    },
                    grid: {
                        color: "rgba(148, 163, 184, 0.13)"
                    }
                }
            }
        };
    }

    function createGcAtChart(canvasId, isModal = false) {
        const canvas = document.getElementById(canvasId);

        if (!canvas || !dashboardData || !dashboardData.gc_at_content) return null;

        return new Chart(canvas, {
            type: "line",
            data: {
                labels: dashboardData.gc_at_content.labels || [],
                datasets: [
                    {
                        label: "GC-content (%)",
                        data: dashboardData.gc_at_content.gc_values || [],
                        borderColor: chartColors.gcLine,
                        backgroundColor: chartColors.gcFill,
                        fill: true,
                        tension: 0.32,
                        pointRadius: 0,
                        pointHoverRadius: 4,
                        borderWidth: 2
                    },
                    {
                        label: "AT-content (%)",
                        data: dashboardData.gc_at_content.at_values || [],
                        borderColor: chartColors.atLine,
                        backgroundColor: chartColors.atFill,
                        fill: true,
                        tension: 0.32,
                        pointRadius: 0,
                        pointHoverRadius: 4,
                        borderWidth: 2
                    }
                ]
            },
            options: gcAtChartOptions(isModal)
        });
    }

    function createGcAtChartWindow(canvasId, startIndex, windowSize) {
        const canvas = document.getElementById(canvasId);

        if (!canvas || !modalGcAtFullData) return null;

        const endIndex = Math.min(
            startIndex + windowSize,
            modalGcAtFullData.labels.length
        );

        return new Chart(canvas, {
            type: "line",
            data: {
                labels: modalGcAtFullData.labels.slice(startIndex, endIndex),
                datasets: [
                    {
                        label: "GC-content (%)",
                        data: modalGcAtFullData.gc.slice(startIndex, endIndex),
                        borderColor: chartColors.gcLine,
                        backgroundColor: chartColors.gcFill,
                        fill: true,
                        tension: 0.32,
                        pointRadius: 0,
                        pointHoverRadius: 4,
                        borderWidth: 2
                    },
                    {
                        label: "AT-content (%)",
                        data: modalGcAtFullData.at.slice(startIndex, endIndex),
                        borderColor: chartColors.atLine,
                        backgroundColor: chartColors.atFill,
                        fill: true,
                        tension: 0.32,
                        pointRadius: 0,
                        pointHoverRadius: 4,
                        borderWidth: 2
                    }
                ]
            },
            options: gcAtChartOptions(true)
        });
    }

    function updateGcAtRangeInfo(startIndex, windowSize) {
        const info = document.getElementById("gcAtRangeInfo");

        if (!info || !modalGcAtFullData) return;

        const endIndex = Math.min(
            startIndex + windowSize,
            modalGcAtFullData.labels.length
        ) - 1;

        const startBp = modalGcAtFullData.labels[startIndex];
        const endBp = modalGcAtFullData.labels[endIndex];

        info.textContent =
            "Показано ділянку: " +
            Number(startBp).toLocaleString("uk-UA") +
            " – " +
            Number(endBp).toLocaleString("uk-UA") +
            " bp";
    }

    function updateGcAtModalWindow(startIndex, windowSize) {
        if (!modalChart || !modalGcAtFullData) return;

        const endIndex = Math.min(
            startIndex + windowSize,
            modalGcAtFullData.labels.length
        );

        modalChart.data.labels =
            modalGcAtFullData.labels.slice(startIndex, endIndex);

        modalChart.data.datasets[0].data =
            modalGcAtFullData.gc.slice(startIndex, endIndex);

        modalChart.data.datasets[1].data =
            modalGcAtFullData.at.slice(startIndex, endIndex);

        modalChart.update();

        updateGcAtRangeInfo(startIndex, windowSize);
    }

    function renderCodonHeatmap(containerId) {
        const container = document.getElementById(containerId);

        if (!container || !dashboardData || !dashboardData.codon_heatmap) return;

        const data = dashboardData.codon_heatmap;
        const maxValue = Math.max(...data.map(function (item) {
            return Number(item.count) || 0;
        }), 1);

        container.innerHTML = "";

        data.forEach(function (item) {
            const count = Number(item.count) || 0;
            const intensity = count / maxValue;

            const cell = document.createElement("div");

            cell.className = "codon-cell";
            cell.style.backgroundColor =
                "rgba(" + chartColors.heatmapBase + ", " + (0.12 + intensity * 0.38).toFixed(3) + ")";
            cell.title = item.codon + ": " + count;

            cell.innerHTML =
                "<span>" + escapeHTML(item.codon) + "</span>" +
                "<small>" + count + "</small>";

            container.appendChild(cell);
        });
    }

    function openChartModal(type) {
        const modal = document.getElementById("chartModal");
        const title = document.getElementById("modalChartTitle");
        const description = document.getElementById("modalChartDescription");
        const area = document.getElementById("modalChartArea");

        if (!modal || !title || !description || !area || !dashboardData) return;

        if (modalChart) {
            modalChart.destroy();
            modalChart = null;
        }

        modalGcAtFullData = null;
        area.innerHTML = "";

        if (type === "composition") {
    title.textContent = "Nucleotide composition";
    description.textContent =
        "Відсотковий склад A, T, G, C та N у завантаженій послідовності.";

    area.className = "modal-chart-area donut-modal-area";
    area.innerHTML = `
        <div class="modal-donut-wrap">
            <canvas id="modalCompositionChart"></canvas>
        </div>
    `;

    modal.classList.add("active");
    modalChart = createCompositionChart("modalCompositionChart", true);
    return;
}

        if (type === "gcAt") {
            title.textContent = "GC / AT content by windows";
            description.textContent =
                "Зміна GC- та AT-вмісту вздовж послідовності у ковзних вікнах. Повзунок дозволяє переглядати послідовність частинами.";

            area.className = "modal-chart-area";
            area.innerHTML = `
                <div class="modal-chart-canvas-wrap">
                    <canvas id="modalGcAtChart"></canvas>
                </div>

                <div class="modal-range-panel">
                    <label for="gcAtRange">Навігація по послідовності</label>
                    <input type="range" id="gcAtRange" min="0" value="0" step="1">
                    <div class="modal-range-info" id="gcAtRangeInfo"></div>
                </div>
            `;

            modal.classList.add("active");

            modalGcAtFullData = {
                labels: dashboardData.gc_at_content.labels || [],
                gc: dashboardData.gc_at_content.gc_values || [],
                at: dashboardData.gc_at_content.at_values || []
            };

            const totalPoints = modalGcAtFullData.labels.length;
            const windowSize = Math.max(20, Math.ceil(totalPoints * 0.15));
            const maxStart = Math.max(0, totalPoints - windowSize);

            const range = document.getElementById("gcAtRange");

            range.max = String(maxStart);
            range.value = "0";

            modalChart = createGcAtChartWindow("modalGcAtChart", 0, windowSize);
            updateGcAtRangeInfo(0, windowSize);

            range.addEventListener("input", function () {
                const start = parseInt(this.value, 10) || 0;
                updateGcAtModalWindow(start, windowSize);
            });

            return;
        }

        if (type === "codon") {
            title.textContent = "Codon usage heatmap";
            description.textContent =
                "Частота використання всіх 64 триплетів у послідовності.";

            area.className = "modal-chart-area";
            area.innerHTML = '<div id="modalCodonHeatmap" class="codon-heatmap"></div>';

            modal.classList.add("active");
            renderCodonHeatmap("modalCodonHeatmap");
        }
    }

    function closeChartModal() {
        const modal = document.getElementById("chartModal");

        if (modal) {
            modal.classList.remove("active");
        }

        if (modalChart) {
            modalChart.destroy();
            modalChart = null;
        }

        modalGcAtFullData = null;
    }

    window.openChartModal = openChartModal;
    window.closeChartModal = closeChartModal;

    document.addEventListener("keydown", function (event) {
        if (event.key === "Escape") {
            closeChartModal();
        }
    });

    initSequenceViewer();

    if (dashboardData && typeof Chart !== "undefined") {
        createCompositionChart("compositionChart");
        createGcAtChart("gcAtContentChart");
        renderCodonHeatmap("codonHeatmap");
    }
});