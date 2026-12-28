/** One explicit list of changes per hypothesis, always relative to the same parent. */
export function hypothesesEditor(panel, report, api, states, describe) {
  const {button, config, el, options, table, ui, update} = api;
  const entries = Object.entries(report.states);
  const networks = report.prediction?.networks ?? [];
  const alternatives = new Map();
  for (const [uid, row] of entries) {
    if (row.evidence.disulfide || !states[row.parent]) continue;
    const choices = [];
    for (const state of states[row.parent]) {
      if (state === 'CYX' || (row.evidence.explicit_name && state !== row.state)) continue;
      if (row.observed_protons?.length && state !== row.state &&
          !(state === 'HIP' && ['HID', 'HIE'].includes(row.state))) continue;
      const sites = state === 'ASH' ? ['OD1', 'OD2'] : state === 'GLH' ? ['OE1', 'OE2'] : [null];
      for (const atom of sites) {
        if (row.state === state && (!atom || row.proton_sites.includes(atom))) continue;
        if (atom && row.observed_protons?.length && !row.proton_sites.includes(atom)) continue;
        choices.push({state, atom, label: atom ? state + ' · ' + atom : describe[state] || state});
      }
    }
    if (choices.length) alternatives.set(uid, choices);
  }
  panel.append(el('h3','Reviewed alternatives'),
    el('p','The original is included. Each alternative starts from the same reference, with the same ligand and waters. No populations are assigned.'));
  if (!alternatives.size) {
    panel.append(el('p','No alternative sites are available for this reference. Explicit source states, observed protons and disulfides constrain the choices.'));
    return;
  }
  const list = el('div', null, 'cs-grid');
  const members = () => config().hypotheses || [];
  function apply(rows) {
    update({hypotheses:rows});
    draw();
  }
  function patch(index, changes) {
    const next = members().map((h, i) => i === index ? {...h, ...changes} : h);
    update({hypotheses:next});
  }
  function draw() {
    list.replaceChildren();
    members().forEach((item,index) => {
      const number = index+1;
      const card = el('section',null,'cs-detail');
      const line = el('div',null,'cs-inline');
      line.append(el('h3','Alternative '+number),button('Remove alternative '+number,() =>
        apply(members().filter((_,i) => i !== index))));
      card.append(line);
      for (const [field,title,placeholder] of [
        ['name','Name','Unique label'],['reason','Reason','Chemical hypothesis or evidence'],
        ['actor','Reviewer','Reviewer name'],
      ]) {
        const box=ui.input('text',placeholder);
        box.setAttribute('aria-label',title+' for alternative '+number);
        box.value=item[field] ?? (field==='actor' ? 'user' : '');
        box.oninput=()=>patch(index,{[field]:box.value});
        card.append(ui.field(title,box));
      }
      const changes=table(['Site','Reference','Alternative','Action']);
      const existing = Object.entries(item.residue_states ?? {});
      function assign(uid,choice) {
        const h=members()[index];
        const residue_states={...h.residue_states};
        const acid_proton_sites={...h.acid_proton_sites};
        if (choice) residue_states[uid]=choice.state;
        else delete residue_states[uid];
        if (choice?.atom) acid_proton_sites[uid]=choice.atom;
        else delete acid_proton_sites[uid];
        patch(index,{residue_states,acid_proton_sites});
        draw();
      }
      for (const [uid,state] of existing) {
        const row=report.states[uid];
        const site=item.acid_proton_sites?.[uid];
        changes.row(uid,row ? [row.state,...row.proton_sites].join(' · ') : 'Unknown site',
                    site ? state+' · '+site : describe[state] || state,
                    button('Revert '+uid,()=>assign(uid,null)));
      }
      if (existing.length) card.append(changes.wrap);
      else card.append(el('p','Add at least one changed assignment.'));
      const siteEntries=[{label:'Choose a residue',value:''}];
      for (const uid of alternatives.keys()) {
        const row=report.states[uid];
        const label=uid+' · '+row.parent+' · '+row.state;
        siteEntries.push({value:uid,label});
      }
      const evidence=el('p');
      evidence.setAttribute('role','status');
      const actions=el('div',null,'cs-inline');
      const residue=options(ui,'Residue for alternative '+number,siteEntries,'',uid=>{
        actions.replaceChildren();
        evidence.textContent='';
        if (!uid) return;
        const row=report.states[uid];
        const groups=(report.prediction?.groups || []).filter(g=>g.residue===uid);
        const context=[
          ...groups.map(g=>g.label+' pKa '+g.pka.toFixed(2)),
          ...networks.filter(n=>n.includes(uid)).map(n=>'Coupled with '+n.filter(k=>k!==uid).join(', ')),
          ...(row.review_reasons || []),
        ];
        evidence.textContent=context.join(' · ');
        for (const choice of alternatives.get(uid)) {
          actions.append(button('Use '+choice.label,()=>assign(uid,choice)));
        }
      });
      card.append(ui.field('Site',residue),evidence,actions);
      list.append(card);
    });
  }
  panel.append(list,button('Add alternative',()=>{
    const taken=new Set(members().map(h=>h.name?.toLowerCase()));
    let number=members().length+1;
    while (taken.has('state-'+number)) number++;
    apply([...members(),{name:'state-'+number,reason:'',actor:'user',residue_states:{},acid_proton_sites:{}}]);
  }));
  draw();
}
