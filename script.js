// Copyright (c) 2026 Charan Bhattarai. MIT License.
const code = document.getElementById('code');
const status = document.getElementById('status');
const download = document.getElementById('download');
const tabs = document.querySelectorAll('nav button');
let latest = 0;
let loaded = false;

async function show(tab) {
  const request = ++latest;
  const file = tab.dataset.file;
  loaded = false;
  tabs.forEach(t => t.setAttribute('aria-pressed', String(t === tab)));
  download.href = file;
  status.textContent = '';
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
    code.textContent = 'Could not load ' + file +
      '. Check the file is in the repository and view the page through a web server.';
  }
}

tabs.forEach(t => t.addEventListener('click', () => show(t)));
document.getElementById('copy').addEventListener('click', async () => {
  if (!loaded) return;
  try {
    await navigator.clipboard.writeText(code.textContent);
    status.textContent = 'Code copied';
  } catch (err) {
    status.textContent = 'Copy failed. Select the code and copy it manually.';
  }
});
show(tabs[0]);
