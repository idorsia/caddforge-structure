/** Explicit, reversible choices for one paired full-complex PDB2PQR experiment. */
export function hydroxylEditor(panel, report, api) {
  const {button, config, el, table, ui, update} = api;
  const choices = () => config().hydroxyl_edits || {};
  const status = el('p');
  status.setAttribute('aria-live', 'polite');
  const refresh = () => {
    const n = Object.keys(choices()).length;
    status.textContent = n ? n + ' selected for the child revision.' : 'No rotations selected. Enter a reason and select each site to apply.';
  };
  panel.append(el('h3','Hydroxyl rotations'),status,
    el('p','Only the angle around the C–O axis is transferred. Offset measures the difference from the suggested H position after preserving the original covalent geometry.'),
    el('p','Contacts show geometry candidates from the paired proposals. The child report recalculates them for your selection. Resolve water edits before running the analysis.'));
  if (report.warnings.length) {
    const details = el('details');
    details.append(el('summary','PDB2PQR warnings · '+report.warnings.length));
    for (const line of report.warnings) details.append(el('p',line));
    panel.append(details);
  }
  const search=ui.input('search','Hydrogen ID, residue or interaction partner');
  search.setAttribute('aria-label','Find a rotation');
  panel.append(ui.field('Find a rotation',search));
  const grid = table(['Site','Rotation','Offset','Contact changes','Review reason','Decision']);
  const preview=el('section',null,'cs-detail');
  preview.hidden=true;
  let pending=0;
  async function show(site) {
    const request=++pending;
    preview.hidden=false;
    preview.replaceChildren(el('h4','Compare '+site),button('Close',()=>{
      pending++;
      preview.replaceChildren();
      preview.hidden=true;
    }));
    try {
      const {signal,apiGet}=api.context();
      const data=await apiGet('/api/v1/ext/structure/review/'+encodeURIComponent(api.source)+
        '?hydroxyl_id='+encodeURIComponent(site),{signal});
      if (signal.aborted || request!==pending || data.site!==site) return;
      preview.append(api.environmentFrame(data,'Hydroxyl environment '+site));
      preview.scrollIntoView({block:'nearest'});
    } catch(error) {
      if (request===pending && !api.context().signal.aborted) preview.append(el('p',error.message));
    }
  }
  const links = new Map();
  for (const [group, label] of [['only_before','Lost'],['only_after','Gained']]) {
    for (const contact of report.contacts[group]) {
      if (!links.has(contact.hydrogen)) links.set(contact.hydrogen,[]);
      links.get(contact.hydrogen).push(label+' '+contact.acceptor_residue+' · '+contact.acceptor);
    }
  }
  const records=[];
  const ordered=[...report.candidates].sort((a,b)=>a.residue.localeCompare(b.residue,'en',{numeric:true}));
  for (const row of ordered) {
    const id = row.site;
    const reason = ui.input('text','Reason for this rotation');
    reason.setAttribute('aria-label','Reason for '+id);
    reason.value = choices()[id] || '';
    const toggle = button('',()=>{
      const next = {...choices()};
      if (id in next) delete next[id];
      else if (reason.value.trim()) next[id] = reason.value.trim();
      else return;
      update({hydroxyl_edits:next});
      sync();
      refresh();
    });
    function sync() {
      const selected = id in choices();
      toggle.disabled = !selected && !reason.value.trim();
      toggle.textContent = selected ? 'Undo' : 'Select';
      toggle.setAttribute('aria-label',toggle.textContent+' '+id);
      toggle.setAttribute('aria-pressed',String(selected));
      reason.readOnly = selected;
    }
    reason.addEventListener('input',sync);
    sync();
    grid.row(report.has_shells ? button(id,()=>show(id)) : id, row.rotation_degrees.toFixed(1)+'°',
      row.proposal_offset_angstrom.toFixed(3)+' Å', (links.get(id)||[]).join(', ') || '—',reason,toggle);
    records.push([grid.body.lastElementChild,[id,row.residue,...(links.get(id)||[])].join(' ').toLowerCase()]);
  }
  refresh();
  search.oninput=()=>{
    const text=search.value.toLowerCase().trim();
    for (const [row,label] of records) row.hidden=!label.includes(text);
  };
  panel.append(grid.wrap,preview);
}
