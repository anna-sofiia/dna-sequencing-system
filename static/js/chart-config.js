/**
 * chart-config.js — єдина палітра та налаштування Chart.js для всього проєкту.
 * Підключається ПЕРЕД будь-яким page-specific JS.
 * <script src="{% static 'js/chart-config.js' %}"></script>
 */

// ── Єдина палітра (відповідає CSS --chart-* змінним) ──
window.DS = {
  // Основні кольори для датасетів (суворий порядок)
  palette: [
    '#3b82f6',  // blue
    '#0d9488',  // teal
    '#8b5cf6',  // violet
    '#f59e0b',  // amber
    '#10b981',  // emerald
    '#f43f5e',  // rose
    '#06b6d4',  // cyan
  ],

  // Синтетичні кольори для конкретних типів даних
  colors: {
    blue:      '#3b82f6',
    blueDark:  '#1d4ed8',
    teal:      '#0d9488',
    violet:    '#8b5cf6',
    amber:     '#f59e0b',
    emerald:   '#10b981',
    rose:      '#f43f5e',
    cyan:      '#06b6d4',
    grid:      'rgba(59,130,246,.10)',
    gridLight: 'rgba(148,163,184,.12)',
  },

  // SNP-серйозність (лоліплоти, теплові карти)
  snpColor(ratio) {
    if (ratio > .75) return '#b91c1c';
    if (ratio > .50) return '#ef4444';
    if (ratio > .25) return '#f87171';
    return '#fca5a5';
  },

  // Загальні налаштування осей
  scales(xTitle = '', yTitle = '') {
    return {
      x: {
        grid: { color: this.colors.gridLight },
        title: { display: !!xTitle, text: xTitle, font: { size: 12, family: "'DM Sans', sans-serif" } },
        ticks: { maxTicksLimit: 12, font: { size: 11 }, callback: v => DS.fmt(v) }
      },
      y: {
        beginAtZero: true,
        grid: { color: this.colors.gridLight },
        title: { display: !!yTitle, text: yTitle, font: { size: 12, family: "'DM Sans', sans-serif" } },
        ticks: { font: { size: 11 }, callback: v => DS.fmt(v) }
      }
    };
  },

  // Formatters
  fmt(v) {
    if (v === null || v === undefined) return '—';
    return Number(v).toLocaleString('uk');
  },
  fmtK(v) {
    if (!v) return '0';
    return v >= 1000 ? (v / 1000).toFixed(1) + 'k' : String(v);
  },
};

// ── Глобальні defaults для Chart.js ──
if (typeof Chart !== 'undefined') {
  Chart.defaults.font.family = "'DM Sans', 'Segoe UI', Arial, sans-serif";
  Chart.defaults.font.size   = 12;
  Chart.defaults.color       = '#64748b';

  Chart.defaults.plugins.legend.labels.boxWidth      = 12;
  Chart.defaults.plugins.legend.labels.borderRadius  = 4;
  Chart.defaults.plugins.legend.labels.padding       = 16;
  Chart.defaults.plugins.legend.labels.font          = { size: 12, weight: '700' };

  Chart.defaults.plugins.tooltip.backgroundColor     = '#0f172a';
  Chart.defaults.plugins.tooltip.titleFont           = { size: 13, weight: '800' };
  Chart.defaults.plugins.tooltip.bodyFont            = { size: 12 };
  Chart.defaults.plugins.tooltip.padding             = 12;
  Chart.defaults.plugins.tooltip.cornerRadius        = 10;
  Chart.defaults.plugins.tooltip.displayColors       = true;
  Chart.defaults.plugins.tooltip.boxPadding          = 4;
}