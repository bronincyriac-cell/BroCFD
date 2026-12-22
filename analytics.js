// Bro CFD: Google Analytics 4. Put your Measurement ID below (Google Analytics > Admin > Data streams).
// It only runs on your own site, never inside Claude or on a local copy.
(() => {
  const ID = 'G-XXXXXXXXXX';
  const host = location.hostname;
  if (!/^G-[A-Z0-9]{6,}$/.test(ID) || ID === 'G-XXXXXXXXXX' || !/(^|\.)brocompiler\.com$|github\.io$/.test(host)) return;
  const s = document.createElement('script'); s.async = true; s.src = 'https://www.googletagmanager.com/gtag/js?id=' + ID; document.head.append(s);
  window.dataLayer = window.dataLayer || []; window.gtag = function () { dataLayer.push(arguments); };
  gtag('js', new Date()); gtag('config', ID);
  // What students do: which step, 2D or 3D, which example, what they run and download.
  const send = (name, p) => gtag('event', name, p);
  document.addEventListener('click', e => {
    const b = e.target.closest('button,label'); if (!b) return;
    const mode = window.BroMode || '2d', a = b.dataset.a, v = b.dataset.v;
    if (b.closest('#tabs') && b.dataset.k) send('cfd_step', { step: b.dataset.k, mode });
    else if (b.closest('#dim') && b.dataset.m) send('cfd_mode', { mode: b.dataset.m });
    else if (a === 'case') send('cfd_example', { example: v, mode });
    else if (a === 'run' || a === 'torun' || (b.id === 'next' && /run the solver/i.test(b.textContent))) send('cfd_run', { mode });
    else if (['zip', 'py', 'copy', 'png', 'csv', 'vtk', 'savecase'].includes(a)) send('cfd_download', { file: a, mode });
  }, true);
  document.addEventListener('change', e => { if (e.target.id === 'file' && e.target.files[0]) send('cfd_upload', { type: e.target.files[0].name.split('.').pop().toLowerCase(), mode: window.BroMode || '2d' }); }, true);
})();
