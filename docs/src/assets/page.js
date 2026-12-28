// The sections of a page in a list on the right of a wide screen, with the current one marked. The style is in site.css; without a script the
// sections stay in the sidebar. Not on the home page, which is as wide as the screen allows.
document.addEventListener("DOMContentLoaded", function () {
  const main = document.querySelector("#documenter .docs-main");
  const page = document.querySelector("#documenter .content");
  if (!main || !page || page.querySelector(".fc-hero")) return;
  const headings = [...page.querySelectorAll(":scope > h2[id], :scope > h3[id]")];
  if (headings.length < 2) return;
  const rail = document.createElement("nav");
  rail.className = "fc-rail";
  rail.setAttribute("aria-label", "On this page");
  const title = document.createElement("p");
  title.textContent = "On this page";
  const list = document.createElement("ul");
  const links = headings.map(function (heading) {
    const item = document.createElement("li");
    if (heading.tagName === "H3") item.className = "is-sub";
    const link = document.createElement("a");
    link.href = "#" + encodeURIComponent(heading.id);
    link.textContent = (heading.querySelector("a.docs-heading-anchor") || heading).textContent;
    item.append(link);
    list.append(item);
    return link;
  });
  rail.append(title, list);
  main.append(rail);
  // the current section is the last one whose heading is above the upper third of the window
  function mark() {
    let current = 0;
    headings.forEach(function (heading, i) {
      if (heading.getBoundingClientRect().top < window.innerHeight / 3) current = i;
    });
    links.forEach(function (link, i) { link.classList.toggle("is-current", i === current); });
  }
  let waiting = false;
  window.addEventListener("scroll", function () {
    if (waiting) return;
    waiting = true;
    requestAnimationFrame(function () { waiting = false; mark(); });
  }, { passive: true });
  mark();
});
