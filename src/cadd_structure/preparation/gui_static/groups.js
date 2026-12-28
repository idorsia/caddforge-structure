/** Named residue groups are reviewer input, independent of predicted coupling. */
export function groupEditor(host, report, api) {
  const {el,button,ui,update,config,sites}=api;
  const residues=new Map(report.residues.filter(r=>r.kind==='protein').map(r=>[r.uid,r.name]));
  if (!residues.size) return;
  const section=el('details');
  const summary=el('summary');
  const groups=el('div',null,'cs-grid');
  const label=ui.input('text','For example, catalytic pair');
  const members=ui.input('text','A:12 A:119');
  label.setAttribute('aria-label','Review group name');
  members.setAttribute('aria-label','Residue IDs to review together');
  const status=el('p');
  status.setAttribute('role','status');
  function draw() {
    const items=Object.entries(config().review_groups || {});
    summary.textContent='Joint state review · '+items.length+' named group'+(items.length===1?'':'s');
    groups.replaceChildren();
    for (const [name,ids] of items) {
      const row=el('div',null,'cs-inline');
      row.append(el('strong',name));
      for (const id of ids) row.append(sites.link(id,(residues.get(id) || 'Unavailable')+' '+id));
      row.append(button('Edit group',()=>{
        label.value=name;
        members.value=ids.join(' ');
        members.focus();
      }),button('Remove group',()=>{
        const next={...config().review_groups};
        delete next[name];
        update({review_groups:next});
        status.textContent='Removed '+name+' from the draft.';
        draw();
      }));
      groups.append(row);
    }
  }
  function save() {
    const name=label.value.trim();
    const ids=members.value.trim().split(/[\s,]+/).filter(Boolean);
    const invalid=ids.filter(id=>!residues.has(id));
    if (!name || !ids.length) {
      status.textContent='Give this group a name and at least one protein residue ID.';
      return;
    }
    if (invalid.length) {
      status.textContent='Check the inspected protein residue IDs for '+invalid.join(', ')+'.';
      return;
    }
    if (new Set(ids).size!==ids.length) {
      status.textContent='Use each residue once per group.';
      return;
    }
    update({review_groups:{...config().review_groups,[name]:ids}});
    draw();
    label.value='';
    members.value='';
    status.textContent='Saved '+name+' in the draft. Run inspection to review these sites.';
  }
  section.append(summary,
    el('p','Add a known catalytic pair, a buried ionizable site or other residues that require a joint decision. This does not assert a measured coupling. Use the same name to replace a group.'),
    groups,ui.field('Review group name',label),ui.field('Residue IDs to review together',members),
    button('Save review group',save),status);
  draw();
  host.append(section);
  return () => {
    label.value='';
    members.value='';
    status.textContent='';
    draw();
  };
}
