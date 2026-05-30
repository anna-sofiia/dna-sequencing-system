const taskId = window.ALIGNMENT_CONFIG.taskId;
const refLen = window.ALIGNMENT_CONFIG.referenceLength;

let currentStart = 0;
let isLoading = false;
let totalLen = refLen;

let allDiffLines = null;
let diffLoading = false;

function getLineLen() {
    return parseInt(document.getElementById('line-len').value, 10);
}

function getBlocksPerPage() {
    return parseInt(document.getElementById('blocks-per-page').value, 10);
}

function getOnlyDiffs() {
    return document.getElementById('only-diffs').checked;
}

function getChunkLen() {
    return getLineLen() * getBlocksPerPage();
}

function applyAlignmentDensity() {
    const box = document.getElementById('alignment-box');

    if (!box) return;

    const lineLen = getLineLen();

    box.classList.remove(
        'line-40',
        'line-60',
        'line-80',
        'line-100',
        'line-120'
    );

    box.classList.add(`line-${lineLen}`);
}

function onSettingsChange() {
    allDiffLines = null;
    applyAlignmentDensity();

    if (getOnlyDiffs()) {
        startAllDiffsLoad();
    } else {
        loadChunk(currentStart);
    }
}

function onDiffsToggle() {
    if (getOnlyDiffs()) {
        startAllDiffsLoad();
    } else {
        hideDiffBanner();
        loadChunk(currentStart);
    }
}

/* ─────────────────────────────── */
/* LOAD ALL MUTATIONS              */
/* ─────────────────────────────── */

async function startAllDiffsLoad() {
    if (diffLoading) return;

    applyAlignmentDensity();

    if (allDiffLines !== null) {
        renderAllDiffs();
        return;
    }

    diffLoading = true;

    const box = document.getElementById('alignment-box');
    const pagination = document.getElementById('pagination');

    showDiffBanner('<span class="spinner-large"></span> Шукаємо всі мутації по всьому вирівнюванню…');

    box.innerHTML = `
        <div class="loading-indicator">
            <span class="spinner-large"></span>
            Завантажуємо індекс мутацій…
        </div>
    `;

    pagination.innerHTML = '';

    try {
        const indexParams = new URLSearchParams({
            task_id: taskId,
            chunk_len: getChunkLen()
        });

        const indexResponse = await fetch(`/api/alignment/diff-index/?${indexParams}`);
        const indexData = await indexResponse.json();

        if (indexData.error || !indexData.chunks) {
            showDiffBanner('⚠ Індекс мутацій не знайдено. Запустіть нове порівняння.');
            box.innerHTML = `
                <div class="loading-indicator" style="color:#be123c;">
                    ⚠ Індекс мутацій не знайдено. Запустіть нове порівняння.
                </div>
            `;
            diffLoading = false;
            return;
        }

        const chunks = indexData.chunks;

        if (!chunks.length) {
            allDiffLines = [];
            renderAllDiffs();
            diffLoading = false;
            return;
        }

        const collectedLines = [];

        for (let i = 0; i < chunks.length; i++) {
            const start = chunks[i];

            showDiffBanner(
                `<span class="spinner-large"></span> Завантажуємо мутації: ` +
                `<strong>${i + 1}</strong> з <strong>${chunks.length}</strong> блоків…`
            );

            box.innerHTML = `
                <div class="loading-indicator">
                    <span class="spinner-large"></span>
                    Завантажуємо блок ${i + 1} з ${chunks.length}…
                </div>
            `;

            const chunkParams = new URLSearchParams({
                task_id: taskId,
                start: start,
                chunk_len: getChunkLen(),
                line_len: getLineLen()
            });

            const chunkResponse = await fetch(`/api/alignment/chunk/?${chunkParams}`);
            const chunkData = await chunkResponse.json();

            if (!chunkData.error && chunkData.lines) {
                const diffLines = chunkData.lines.filter(line => line.has_diff);
                collectedLines.push(...diffLines);
            }
        }

        allDiffLines = collectedLines;
        diffLoading = false;

        renderAllDiffs();

    } catch (error) {
        showDiffBanner('⚠ Помилка завантаження мутацій.');
        box.innerHTML = `
            <div class="loading-indicator" style="color:#be123c;">
                ⚠ Помилка завантаження мутацій: ${error.message}
            </div>
        `;
        diffLoading = false;
    }
}

function renderAllDiffs() {
    const box = document.getElementById('alignment-box');
    const pagination = document.getElementById('pagination');

    pagination.innerHTML = '';

    if (!allDiffLines || allDiffLines.length === 0) {
        showDiffBanner('✓ Мутацій не знайдено по всьому вирівнюванню.');
        box.innerHTML = `
            <div class="loading-indicator">
                ✓ Мутацій не знайдено по всьому вирівнюванню.
            </div>
        `;
        return;
    }

    showDiffBanner(
        `Показано <strong>${allDiffLines.length.toLocaleString('uk-UA')}</strong> рядків з мутаціями ` +
        `по всьому вирівнюванню.`
    );

    renderAlignmentLines(allDiffLines, true);
}

/* ─────────────────────────────── */
/* NORMAL MODE                     */
/* ─────────────────────────────── */

async function loadChunk(start) {
    if (isLoading) return;

    applyAlignmentDensity();

    isLoading = true;

    const chunkLen = getChunkLen();
    const box = document.getElementById('alignment-box');
    const endEstimated = Math.min(start + chunkLen, refLen);

    box.innerHTML = `
        <div class="loading-indicator">
            <span class="spinner-large"></span>
            Завантажуємо позиції
            ${start.toLocaleString('uk-UA')} – ${endEstimated.toLocaleString('uk-UA')}…
        </div>
    `;

    const params = new URLSearchParams({
        task_id: taskId,
        start: start,
        chunk_len: chunkLen,
        line_len: getLineLen()
    });

    try {
        const response = await fetch(`/api/alignment/chunk/?${params}`);
        const data = await response.json();

        if (data.error) {
            box.innerHTML = `
                <div class="loading-indicator" style="color:#be123c;">
                    ⚠ ${data.error}
                </div>
            `;
            isLoading = false;
            return;
        }

        totalLen = data.total;
        currentStart = start;

        renderAlignment(data);
        renderPagination(data);

    } catch (error) {
        box.innerHTML = `
            <div class="loading-indicator" style="color:#be123c;">
                ⚠ Помилка завантаження
            </div>
        `;
    }

    isLoading = false;
}

/* ─────────────────────────────── */
/* RENDER                          */
/* ─────────────────────────────── */

function renderAlignment(data) {
    renderAlignmentLines(data.lines || [], false);
}

function renderAlignmentLines(lines, diffMode) {
    const box = document.getElementById('alignment-box');

    if (!lines.length) {
        box.innerHTML = `
            <div class="loading-indicator">
                ${diffMode ? '✓ Мутацій не знайдено' : 'Немає даних для відображення'}
            </div>
        `;
        return;
    }

    let html = '';

    for (const line of lines) {
        const blockClass = line.has_diff
            ? 'alignment-block has-diff'
            : 'alignment-block';

        html += `<div class="${blockClass}">`;

        html += `<div class="aln-row">`;
        html += `<span class="aln-pos">${line.position.toLocaleString('uk-UA')}</span>`;
        html += `<span class="aln-label ref">Референс</span>`;
        html += `<span class="aln-seq">${colorizeSeq(line.seq1, line.position, 'Референс')}</span>`;
        html += `</div>`;

        html += `<div class="aln-row">`;
        html += `<span class="aln-pos"></span>`;
        html += `<span class="aln-label empty">·</span>`;
        html += `<span class="aln-match">${escMatch(line.match)}</span>`;
        html += `</div>`;

        html += `<div class="aln-row">`;
        html += `<span class="aln-pos"></span>`;
        html += `<span class="aln-label query">Зразок</span>`;
        html += `<span class="aln-seq">${colorizeSeq(line.seq2, line.position, 'Зразок')}</span>`;
        html += `</div>`;

        html += `</div>`;
    }

    box.innerHTML = html;
}

function colorizeSeq(chars, startPosition, sequenceName) {
    let realPosition = startPosition;

    return chars.map(nt => {
        const char = escapeHtml(nt.char);
        const type = nt.type || 'match';
        const isGap = nt.char === '-';

        const title = isGap
            ? `${sequenceName}: gap біля позиції ${realPosition.toLocaleString('uk-UA')}`
            : `${sequenceName}: позиція ${realPosition.toLocaleString('uk-UA')}, нуклеотид ${char}`;

        const html =
            `<span class="aln-nt nt-${type}" ` +
            `data-pos="${realPosition}" ` +
            `data-nt="${char}" ` +
            `title="${escapeHtml(title)}">${char}</span>`;

        if (!isGap) {
            realPosition++;
        }

        return html;
    }).join('');
}

function escMatch(match) {
    return match.split('').map(char => {
        if (char === '|') {
            return `<span class="aln-match-char">|</span>`;
        }

        return `<span class="aln-match-char empty">·</span>`;
    }).join('');
}

function escapeHtml(value) {
    return String(value)
        .replace(/&/g, '&amp;')
        .replace(/</g, '&lt;')
        .replace(/>/g, '&gt;')
        .replace(/"/g, '&quot;')
        .replace(/'/g, '&#039;');
}

/* ─────────────────────────────── */
/* PAGINATION                      */
/* ─────────────────────────────── */

function renderPagination(data) {
    const pagination = document.getElementById('pagination');
    const chunkLen = getChunkLen();
    const total = data.total;
    const totalPages = Math.ceil(total / chunkLen);
    const currentPage = Math.floor(currentStart / chunkLen);

    if (totalPages <= 1) {
        pagination.innerHTML = '';
        return;
    }

    let html = '';

    html += `
        <button class="page-btn" ${currentPage === 0 ? 'disabled' : ''}
                onclick="loadChunk(${(currentPage - 1) * chunkLen})">
            ← Попередня
        </button>
    `;

    const startPage = Math.max(0, currentPage - 2);
    const endPage = Math.min(totalPages - 1, currentPage + 2);

    if (startPage > 0) {
        html += `<button class="page-btn" onclick="loadChunk(0)">1</button>`;

        if (startPage > 1) {
            html += `<span class="page-info">…</span>`;
        }
    }

    for (let page = startPage; page <= endPage; page++) {
        html += `
            <button class="page-btn ${page === currentPage ? 'active' : ''}"
                    onclick="loadChunk(${page * chunkLen})">
                ${page + 1}
            </button>
        `;
    }

    if (endPage < totalPages - 1) {
        if (endPage < totalPages - 2) {
            html += `<span class="page-info">…</span>`;
        }

        html += `
            <button class="page-btn" onclick="loadChunk(${(totalPages - 1) * chunkLen})">
                ${totalPages}
            </button>
        `;
    }

    html += `
        <button class="page-btn" ${currentPage >= totalPages - 1 ? 'disabled' : ''}
                onclick="loadChunk(${(currentPage + 1) * chunkLen})">
            Наступна →
        </button>
    `;

    const positionStart = (currentStart + 1).toLocaleString('uk-UA');
    const positionEnd = Math.min(currentStart + chunkLen, total).toLocaleString('uk-UA');
    const positionTotal = total.toLocaleString('uk-UA');

    html += `
        <span class="page-info">
            ${positionStart} – ${positionEnd} з ${positionTotal} bp
        </span>
    `;

    pagination.innerHTML = html;
}

/* ─────────────────────────────── */
/* JUMP                            */
/* ─────────────────────────────── */

function jumpToPosition() {
    const rawValue = parseInt(document.getElementById('jump-pos').value, 10) - 1;

    if (Number.isNaN(rawValue) || rawValue < 0 || rawValue >= refLen) {
        alert(`Введіть позицію від 1 до ${refLen.toLocaleString('uk-UA')}`);
        return;
    }

    if (getOnlyDiffs()) {
        document.getElementById('only-diffs').checked = false;
        hideDiffBanner();
    }

    const chunkLen = getChunkLen();
    loadChunk(Math.floor(rawValue / chunkLen) * chunkLen);
}

/* ─────────────────────────────── */
/* BANNER                          */
/* ─────────────────────────────── */

function showDiffBanner(html) {
    const banner = document.getElementById('diff-banner');
    banner.innerHTML = html;
    banner.style.display = 'block';
}

function hideDiffBanner() {
    const banner = document.getElementById('diff-banner');
    banner.style.display = 'none';
}

/* INIT */

applyAlignmentDensity();
loadChunk(0);