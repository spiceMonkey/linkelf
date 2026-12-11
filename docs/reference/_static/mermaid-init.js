// Draws the manual's Mermaid diagrams (<pre class="mermaid"> in a raw HTML block) with the vendored copy of Mermaid
// (docs/assets/vendor/mermaid.min.js, MIT, see MERMAID-LICENSE.txt beside it), which conf.py copies into _static.
// The copy is loaded only on a page that has a diagram, and a diagram is drawn again when the theme changes.
(function () {
  var here = (document.currentScript && document.currentScript.src) || '';
  var src = here.replace(/mermaid-init\.js(\?.*)?$/, 'mermaid.min.js');
  var root = document.documentElement;

  function theme() { return root.getAttribute('data-theme') === 'dark' ? 'dark' : 'default'; }

  function load() {
    return new Promise(function (resolve, reject) {
      if (window.mermaid) { resolve(window.mermaid); return; }
      var s = document.createElement('script');
      s.src = src;
      s.onload = function () { window.mermaid ? resolve(window.mermaid) : reject(new Error('no mermaid global')); };
      s.onerror = function () { reject(new Error('could not load ' + src)); };
      document.head.appendChild(s);
    });
  }

  function start() {
    var nodes = Array.prototype.slice.call(document.querySelectorAll('pre.mermaid'));
    if (!nodes.length || !src) return;
    nodes.forEach(function (n) { n.dataset.src = n.textContent; });
    var drawn = '';
    function draw() {
      if (theme() === drawn) return;
      drawn = theme();
      load().then(function (mermaid) {
        mermaid.initialize({ startOnLoad: false, theme: drawn, flowchart: { useMaxWidth: true } });
        nodes.forEach(function (n) { n.removeAttribute('data-processed'); n.textContent = n.dataset.src; });
        return mermaid.run({ nodes: nodes });
      }).catch(function (e) { console.error('mermaid:', e); });
    }
    new MutationObserver(draw).observe(root, { attributes: true, attributeFilter: ['data-theme'] });
    draw();
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
})();
