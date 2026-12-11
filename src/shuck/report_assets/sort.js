// Tables and anchors also work with scripting disabled.
for (const table of document.querySelectorAll("table.sortable")) {
  const headers = [...table.tHead.rows[0].cells];
  for (const [index, header] of headers.entries()) {
    const button = document.createElement("button");
    button.textContent = header.textContent;
    button.title = "Sort by " + button.textContent;
    header.replaceChildren(button);
    button.addEventListener("click", () => {
      const ascending = header.getAttribute("aria-sort") !== "ascending";
      for (const h of headers) h.removeAttribute("aria-sort");
      header.setAttribute("aria-sort", ascending ? "ascending" : "descending");
      const value = row => row.cells[index].textContent.trim();
      const rows = [...table.tBodies[0].rows];
      rows.sort((a,b) => {
        const x = value(a), y = value(b);
        if (x === "—" || y === "—") return (x === "—") - (y === "—");
        const diff = Number.isFinite(+x) && Number.isFinite(+y)
          ? +x - +y : x.localeCompare(y, undefined, {numeric:true});
        return ascending ? diff : -diff;
      });
      table.tBodies[0].append(...rows);
    });
  }
}
