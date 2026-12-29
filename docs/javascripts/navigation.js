(() => {
  const sidebar = document.querySelector(".md-sidebar--primary");
  if (!sidebar) return;

  // Give the browser natural break points without changing copied text.
  function wrapName(name, separator) {
    const parts = name.split(separator);
    return parts.flatMap((part, i) => i ? [separator, document.createElement("wbr"), part] : [part]);
  }

  // Package names are already represented by the navigation tree.
  for (const label of sidebar.querySelectorAll(".md-nav__link .md-ellipsis")) {
    const name = label.textContent.trim();
    if (!name.startsWith("schubmult.")) continue;
    label.title = name;
    label.replaceChildren(...wrapName(name.split(".").pop(), "_"));
  }

  const title = document.querySelector(".md-content h1")?.firstChild;
  if (title?.textContent.startsWith("schubmult.")) {
    title.replaceWith(...wrapName(title.textContent, "."));
  }

  const handle = document.createElement("div");
  handle.className = "nav-resizer";
  handle.tabIndex = 0;
  handle.title = "Resize navigation by dragging or using the arrow keys";
  handle.setAttribute("role", "separator");
  handle.setAttribute("aria-label", "Resize navigation");
  handle.setAttribute("aria-orientation", "vertical");
  sidebar.append(handle);

  let preferred = __md_get("navigation-width") ?? 300;
  function resize(width) {
    const max = Math.min(420, Math.floor(window.innerWidth * 0.9));
    const min = Math.min(180, max);
    const size = Math.round(Math.max(min, Math.min(width, max)));
    sidebar.style.width = `${size}px`;
    handle.setAttribute("aria-valuemin", min);
    handle.setAttribute("aria-valuemax", max);
    handle.setAttribute("aria-valuenow", size);
  }

  function saveWidth() {
    preferred = sidebar.offsetWidth;
    __md_set("navigation-width", preferred);
  }

  resize(preferred);
  window.addEventListener("resize", () => resize(preferred));

  let offset;
  handle.addEventListener("pointerdown", event => {
    if (event.button !== 0 || !event.isPrimary) return;
    offset = event.clientX - sidebar.offsetWidth;
    handle.setPointerCapture(event.pointerId);
  });
  handle.addEventListener("pointermove", event => {
    if (handle.hasPointerCapture(event.pointerId)) resize(event.clientX - offset);
  });
  handle.addEventListener("lostpointercapture", saveWidth);
  handle.addEventListener("keydown", event => {
    const width = sidebar.offsetWidth;
    const sizes = { ArrowLeft: width - 16, ArrowRight: width + 16, Home: 0, End: Infinity };
    if (!(event.key in sizes)) return;
    event.preventDefault();
    resize(sizes[event.key]);
    saveWidth();
  });
})();
