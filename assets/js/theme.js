/* Applies the saved colour theme before first paint (loaded in <head>). */
(function () {
  var t = 'dark';
  try { t = localStorage.getItem('cryo-theme') || 'dark'; } catch (e) {}
  document.documentElement.setAttribute('data-theme', t);
})();
