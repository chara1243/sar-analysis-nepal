// Copyright (c) 2026 Charan Bhattarai. MIT License.
const code = document.getElementById('code');
const statusLine = document.getElementById('status');
const tabs = document.querySelectorAll('.tab');
let latest = 0;
let loaded = false;

async function show(tab) {
  const request = ++latest;
  const file = tab.dataset.file;
  loaded = false;
  tabs.forEach(t => t.setAttribute('aria-pressed', String(t === tab)));
  statusLine.textContent = '';
  code.textContent = 'Loading code…';
  try {
    const res = await fetch(file);
    if (!res.ok) throw new Error(res.status);
    const text = await res.text();
    if (request !== latest) return;
    code.textContent = text;
    loaded = true;
  } catch (err) {
    if (request !== latest) return;
    code.textContent = 'Could not load ' + file + '. Check that it exists in the repository.';
  }
}

tabs.forEach(t => t.addEventListener('click', () => show(t)));
document.getElementById('copy').addEventListener('click', async () => {
  if (!loaded) return;
  try {
    await navigator.clipboard.writeText(code.textContent);
    statusLine.textContent = 'Code copied';
  } catch (err) {
    statusLine.textContent = 'Copy failed. Select the code and copy it manually.';
  }
});
show(tabs[0]);
