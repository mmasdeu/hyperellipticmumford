
function copyText(id) {
  const t = document.getElementById(id).textContent;
  navigator.clipboard.writeText(t).then(() => toast('Copied to clipboard'));
}
function toast(msg) {
  let el = document.querySelector('.toast');
  if (!el) { el = document.createElement('div'); el.className = 'toast'; document.body.appendChild(el); }
  el.textContent = msg; el.classList.add('show'); setTimeout(() => el.classList.remove('show'), 1400);
}
document.addEventListener('DOMContentLoaded', () => {
  const table = document.querySelector('table.list');
  if (!table) return;
  const rows = () => Array.from(table.tBodies[0].rows);
  const q = document.getElementById('q'), rk = document.getElementById('rank'), src = document.getElementById('src'), rtype = document.getElementById('rtype');
  function filter() {
    const s = (q.value || '').toLowerCase();
    rows().forEach(r => {
      const ok = (!s || r.textContent.toLowerCase().includes(s) || r.dataset.source.toLowerCase().includes(s)) &&
                 (!rk.value || r.dataset.rank === rk.value) &&
                 (!src || !src.value || r.dataset.source === src.value) &&
                 (!rtype || !rtype.value || r.dataset.type === rtype.value);
      r.style.display = ok ? '' : 'none';
    });
  }
  [q, rk, src, rtype].forEach(el => el && el.addEventListener('input', filter));
  table.querySelectorAll('th').forEach((th, i) => th.addEventListener('click', () => {
    const asc = !th.classList.contains('sorted-asc');
    table.querySelectorAll('th').forEach(h => h.classList.remove('sorted-asc', 'sorted-desc'));
    th.classList.add(asc ? 'sorted-asc' : 'sorted-desc');
    const key = r => { const c = r.cells[i]; return c.dataset.sort !== undefined ? c.dataset.sort : c.textContent.trim(); };
    const num = rows().every(r => key(r) === '' || !isNaN(parseFloat(key(r))));
    rows().sort((a, b) => {
      let x = key(a), y = key(b);
      if (num) { x = parseFloat(x); y = parseFloat(y); x = isNaN(x) ? Infinity : x; y = isNaN(y) ? Infinity : y; }
      return (x > y ? 1 : x < y ? -1 : 0) * (asc ? 1 : -1);
    }).forEach(r => table.tBodies[0].appendChild(r));
  }));
});
