// The site follows the theme of the system, unless the reader picks one in the settings. Until 2026-12-28 a script saved documenter-dark for
// every reader, and the sites of all the packages share one localStorage: a dark theme that the reader did not pick is forgotten here.
(function () {
  var PICKED = "documenter-theme-picked";
  try {
    if (window.localStorage.getItem("documenter-theme") === "documenter-dark" && window.localStorage.getItem(PICKED) !== "documenter-dark") {
      window.localStorage.removeItem("documenter-theme");
      set_theme_from_local_storage();
    }
    document.addEventListener("change", function (event) {
      if (event.target && event.target.id === "documenter-themepicker") window.localStorage.setItem(PICKED, event.target.value);
    });
  } catch (e) {}
})();
