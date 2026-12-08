# Review page for Step 0 - Sample sheet: the draft SampleList as an editable table (pipeline/steps/00_samplesheet.R).
# Tools: groups from a LIMS column, set the group of a range of rows, rename a group, spike layout, automatic Replicate / Label.
# Every edit is checked with Load's rules on the page; Send to Claude sends the whole table (field "sheet") with choice "save".

review_samplesheet <- function(run_dir) {
  summ <- fromJSON(file.path(run_dir, "steps", "00_samplesheet", "summary.json"), simplifyVector = FALSE)
  saved <- identical(summ$action, "save")
  L <- summ$lims
  info <- paste0('<div class="tiles">',
    sprintf('<div class="tile"><div class="v">%s</div><div class="l">order</div></div>', esc(L$order_id %||% "?")),
    sprintf('<div class="tile"><div class="v">%s</div><div class="l">project</div></div>', esc(L$project %||% "?")),
    sprintf('<div class="tile"><div class="v">%s</div><div class="l">customer</div></div>', esc(L$customer %||% "?")),
    sprintf('<div class="tile"><div class="v">%s</div><div class="l">principal investigator</div></div>', esc(L$pi %||% "?")),
    sprintf('<div class="tile"><div class="v">%s / %s</div><div class="l">samples in the order / runs in the report</div></div>', L$samples, length(summ$runs)),
    '</div>')
  msgs <- c(unlist(summ$checks), unlist(summ$notes))
  gf <- summ$group_from %||% ""
  intro <- if (saved) sprintf('<p><b>Saved</b> as <code>%s</code> (%s). Load uses this file.</p>', esc(summ$saved), esc(summ$source %||% ""))
    else paste0('<p>This is a first draft from the LIMS export and the report&apos;s run names. ',
      if (nzchar(gf)) sprintf('Groups come from the LIMS <b>%s</b> column (%s). ', esc(gf), esc(summ$candidates[[gf]]$rule)) else '<b>The LIMS names and notes don&apos;t give groups</b>: type them in the table, or use <b>Set group</b> for a range of rows. ',
      'Check the groups against the customer&apos;s email, fix anything in the table, then choose <b>Save this sheet</b> below and press <b>Send to Claude</b>.</p>')
  data <- list(rows = summ$rows, runs = summ$runs, candidates = summ$candidates, group_from = gf, saved = saved,
               spqc_ids = summ$lims$spqc_ids, problems = summ$problems)
  js_data <- gsub("</", "<\\/", toJSON(data, auto_unbox = TRUE, null = "null", na = "null", digits = NA), fixed = TRUE)
  lims_tbl <- summ$lims$table
  lims_df <- if (length(lims_tbl)) as.data.frame(do.call(rbind, lapply(lims_tbl, function(r) vapply(r, function(v) esc(v %||% ""), ""))), check.names = FALSE) else NULL
  body <- paste0('<section><h2>', if (saved) "Sample sheet saved" else "Review needed: edit the draft sample sheet", '</h2>', intro,
    if (length(msgs)) paste0('<ul class="msgs">', paste0('<li>', esc(msgs), '</li>', collapse = ""), '</ul>') else '', info, '</section>',
    '<section><h2>Sample sheet</h2>',
    if (!saved) paste0('<div class="sstools">',
      '<label>Groups from <select id="t_from"></select></label> <button type="button" id="t_from_go">Use</button>',
      '<span class="sep"></span><label>Set group: rows <input id="t_a" type="number" min="1" style="width:4em"> to <input id="t_b" type="number" min="1" style="width:4em"> = <input id="t_g" size="16" placeholder="group name"></label> <button type="button" id="t_set">Set</button>',
      '<span class="sep"></span><label>Rename group <select id="t_old"></select> to <input id="t_new" size="16"></label> <button type="button" id="t_ren">Rename</button>',
      '<span class="sep"></span><label>QC spike <select id="t_spike"><option value="standard">standard (1, 2, 1, 2 ...; SPQC 1.5)</option><option value="none">none (0)</option></select></label> <button type="button" id="t_spk">Apply</button>',
      '<span class="sep"></span><label><input type="checkbox" id="t_auto" checked> Replicate and Label follow Group (Group_1, Group_2 ...)</label></div>') else '',
    '<div class="sswrap"><table class="sstable" id="sst"><thead><tr><th>Row (Raw_Order)</th><th>Run</th><th>LIMS name</th><th>LIMS notes</th>',
    '<th>ID</th><th>Group</th><th>Replicate</th><th>Label</th><th>QC Spike Level</th><th>Set</th><th>ID matches run</th></tr></thead><tbody></tbody></table></div>',
    '<div id="ssprob"></div>',
    '<p class="note">Row = the run&apos;s position in the report, which is the order Load matches samples to data (not editable). ',
    'The ID must match its run name (Load&apos;s check): <code>152270</code> for <code>ID152270_01_...</code>, <code>152692_2</code> for the 2nd injection <code>ID152692_02_...</code>, <code>spqc_01</code> for <code>spqc_01_...</code>. ',
    'Group names: letters, digits and _ only; every group needs at least 2 samples.</p></section>',
    if (!is.null(lims_df)) paste0('<section><details><summary>The LIMS export (', esc(basename(summ$inputs$lims)), ', sheet ', esc(L$sheet), ')</summary>', html_table(lims_df), '</details></section>') else '',
    '<script>window.SS = ', js_data, ';</script><script>', SS_JS, '</script>')
  extra <- '<style>
.sstools { display:flex; flex-wrap:wrap; gap:.4em .6em; align-items:center; margin:.4em 0 .8em; }
.sstools .sep { width:1px; height:1.4em; background:var(--grid); margin:0 .3em; }
.sswrap { overflow-x:auto; } .sstable { border-collapse:collapse; font-size:13px; }
.sstable th, .sstable td { border-bottom:1px solid var(--grid); padding:3px 6px; text-align:left; white-space:nowrap; }
.sstable td.ro { color:var(--text-secondary); } .sstable td.run { font-family:monospace; font-size:12px; }
.sstable input { font:inherit; padding:1px 3px; border:1px solid var(--grid); background:var(--surface-1); color:inherit; }
.sstable tr.spqc td { background:var(--surface-2, rgba(127,127,127,.06)); }
.sstable .bad, #ssprob .bad { color:var(--warn-ink); font-weight:600; } .sstable input.bad { border-color:var(--warn-ink); }
ul.msgs li { margin:.2em 0; }
</style>'
  write_review_page(run_dir, "00_samplesheet", "Step 0 - Sample sheet", if (saved) "Saved" else "Waiting for the analyst",
                    if (saved) "done" else "waiting", body, extra_head = extra)
}

SS_JS <- '
(function () {
  const S = window.SS, rows = S.rows.map(r => Object.assign({}, r)), editable = !S.saved;
  const COLS = ["ID", "Group", "Replicate", "Label", "QC Spike Level", "Set"];
  const tb = document.querySelector("#sst tbody"), prob = document.getElementById("ssprob");
  const $ = id => document.getElementById(id), str = v => v === null || v === undefined ? "" : String(v);
  const clean = g => g.replace(/[^A-Za-z0-9_]+/g, "_").replace(/_+/g, "_").replace(/^_|_$/g, "");
  rows.sort((a, b) => a.Raw_Order - b.Raw_Order);
  const labelEdited = new Set();
  // Load: the part before "_" is in the run name, and "<id>_<n>" matches "<id>_0*<n>".
  const idOk = (id, run) => { const p = str(id).split("_"); if (!p[0] || !run || run.indexOf(p[0]) < 0) return false;
    if (p.length < 2) return true; try { return new RegExp(p[0].replace(/[.*+?^${}()|[\\]\\\\]/g, "\\\\$&") + "_0*" + p[1]).test(run); } catch (e) { return false; } };
  const renumber = () => { if (editable && !$("t_auto").checked) return; const n = {};
    rows.forEach(r => { const g = str(r.Group); n[g] = (n[g] || 0) + 1; r.Replicate = g ? n[g] : ""; if (!labelEdited.has(r.Raw_Order)) r.Label = g ? g + "_" + n[g] : ""; }); };
  const problems = () => { const p = [], cnt = {}, ids = {}, labs = {};
    rows.forEach(r => { const g = str(r.Group); if (g) cnt[g] = (cnt[g] || 0) + 1; ids[r.ID] = (ids[r.ID] || 0) + 1; if (r.Label) labs[r.Label] = (labs[r.Label] || 0) + 1; });
    const nog = rows.filter(r => !str(r.Group)).map(r => r.Raw_Order); if (nog.length) p.push("No group in row(s) " + nog.join(", "));
    const badg = Object.keys(cnt).filter(g => g !== clean(g)); if (badg.length) p.push("Group names may only have letters, digits and _: " + badg.join(", "));
    const one = Object.keys(cnt).filter(g => cnt[g] === 1); if (one.length) p.push("Groups with one sample (the Filter step fails on them): " + one.join(", "));
    const dupi = Object.keys(ids).filter(k => ids[k] > 1); if (dupi.length) p.push("Duplicate IDs: " + dupi.join(", "));
    const dupl = Object.keys(labs).filter(k => labs[k] > 1); if (dupl.length) p.push("Duplicate labels: " + dupl.join(", "));
    const nn = rows.filter(r => str(r["QC Spike Level"]) === "" || isNaN(Number(r["QC Spike Level"]))).map(r => r.Raw_Order); if (nn.length) p.push("QC Spike Level is not a number in row(s) " + nn.join(", "));
    const bad = rows.filter(r => !idOk(r.ID, S.runs[r.Raw_Order - 1])).map(r => r.Raw_Order); if (bad.length) p.push("ID does not match its run in row(s) " + bad.join(", "));
    return p; };
  const sync = () => { const out = rows.map(r => { const o = { Raw_Order: r.Raw_Order }; COLS.forEach(k => o[k] = str(r[k])); return o; });
    if (window.dpdpSetField) window.dpdpSetField("sheet", JSON.stringify(out), true); };
  const groupsList = () => [...new Set(rows.map(r => str(r.Group)).filter(g => g))];
  const draw = () => {
    tb.innerHTML = "";
    rows.forEach(r => { const tr = document.createElement("tr"); if (str(r.Group) === "SPQC") tr.className = "spqc";
      const ro = (t, cls) => { const td = document.createElement("td"); td.className = "ro " + (cls || ""); td.textContent = t; tr.appendChild(td); };
      ro(r.Raw_Order); ro(S.runs[r.Raw_Order - 1], "run"); ro(str(r.lims_name)); ro(str(r.lims_notes));
      COLS.forEach(k => { const td = document.createElement("td");
        if (!editable) td.textContent = str(r[k]);
        else { const i = document.createElement("input"); i.value = str(r[k]); i.size = k === "ID" || k === "Group" || k === "Label" ? 16 : 5;
          i.addEventListener("change", () => { r[k] = i.value.trim(); if (k === "Label") labelEdited.add(r.Raw_Order); if (k === "Group") renumber(); refresh(); });
          if (k === "ID" && !idOk(r.ID, S.runs[r.Raw_Order - 1])) i.classList.add("bad");
          if (k === "Group" && !str(r.Group)) i.classList.add("bad");
          td.appendChild(i); }
        tr.appendChild(td); });
      const m = document.createElement("td"); const ok = idOk(r.ID, S.runs[r.Raw_Order - 1]); m.innerHTML = ok ? "yes" : "<span class=\\"bad\\">NO</span>"; tr.appendChild(m);
      tb.appendChild(tr); });
    const p = problems();
    prob.innerHTML = p.length ? "<p class=\\"bad\\">Not ready to save:</p><ul>" + p.map(x => "<li>" + x.replace(/</g, "&lt;") + "</li>").join("") + "</ul>"
                              : (editable ? "<p><b>Ready to save.</b> Every row has a group and its ID matches its run.</p>" : "");
    if (editable) { const o = $("t_old"); o.innerHTML = ""; groupsList().forEach(g => { const e = document.createElement("option"); e.textContent = g; o.appendChild(e); }); }
    return p; };
  const refresh = () => { draw(); sync(); };
  if (editable) {
    const f = $("t_from"); Object.keys(S.candidates || {}).forEach(c => { const e = document.createElement("option"); e.value = c; e.textContent = "LIMS " + c + " (" + S.candidates[c].n + " groups)"; f.appendChild(e); });
    const none = document.createElement("option"); none.value = ""; none.textContent = "none (clear the groups)"; f.appendChild(none); f.value = S.group_from;
    $("t_from_go").onclick = () => { const c = S.candidates[f.value]; rows.forEach(r => { if (str(r.Group) === "SPQC") return;
      const id = String(r.ID).split("_")[0]; r.Group = c ? (c.group[r.ID] || c.group[id] || "") : ""; }); labelEdited.clear(); renumber(); refresh(); };
    $("t_set").onclick = () => { const a = Number($("t_a").value), b = Number($("t_b").value || $("t_a").value), g = clean($("t_g").value.trim());
      if (!a || !g) return; rows.forEach(r => { if (r.Raw_Order >= Math.min(a, b) && r.Raw_Order <= Math.max(a, b)) r.Group = g; }); renumber(); refresh(); };
    $("t_ren").onclick = () => { const o = $("t_old").value, n = clean($("t_new").value.trim()); if (!o || !n) return;
      rows.forEach(r => { if (str(r.Group) === o) r.Group = n; }); renumber(); refresh(); };
    $("t_spk").onclick = () => { let k = 0; const std = $("t_spike").value === "standard";
      rows.forEach(r => { r["QC Spike Level"] = !std ? 0 : str(r.Group) === "SPQC" ? 1.5 : (k++ % 2 === 0 ? 1 : 2); }); refresh(); };
    $("t_auto").onchange = () => { if ($("t_auto").checked) { labelEdited.clear(); renumber(); refresh(); } };
    // Send to Claude: a save needs a sheet that passes the checks
    document.addEventListener("click", e => { if (!e.target.classList || !e.target.classList.contains("dsend")) return;
      const ch = document.querySelector("input[name=dchoice]:checked"); if (!ch || ch.value !== "save") return;
      sync(); const p = problems(); if (p.length) { e.stopImmediatePropagation(); e.preventDefault(); prob.scrollIntoView({ behavior: "smooth" });
        const m = document.querySelector(".dmsg"); if (m) m.textContent = "Not sent: fix the sheet first (see the list under the table)."; } }, true);
  }
  draw();
  document.addEventListener("DOMContentLoaded", sync);
})();
'
