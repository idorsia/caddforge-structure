/** Water edits are always resolved to explicit IDs. No executable filters reach a worker. */
import { networkPreview, waterNetworks } from './water-networks.js';

export function waterDecisionSummary(waters,choices) {
  const edits=Array.from(choices.values());
  const count=action=>edits.filter(edit=>edit.action===action).length;
  const removals=count('remove'), restorations=count('restore');
  return [
    waters.length+' retained in source ('+waters.filter(w=>w.protected).length+' protected)',
    'Draft decisions',count('retain')+' to retain',count('protect')+' to protect',
    removals+(removals===1?' removal':' removals'),
    restorations+(restorations===1?' restoration':' restorations')
  ].join(' · ');
}

export function bulkWaterCandidates(waters,choices) {
  return waters.filter(w=>!w.protected && !w.manually_retained && !choices.has(w.id));
}

export function waterEditor(root, evidence, api) {
  const {el, button, ui, table, options, config, update, context, source}=api;
  const waters=Object.values(evidence.waters);
  const groups=waterNetworks(waters);
  const actions=new Map();
  for (const item of evidence.actions || []) {
    if (!actions.has(item.water_id)) actions.set(item.water_id,[]);
    actions.get(item.water_id).push(item);
  }
  const outside=evidence.inventory?.outside_assembly || [];
  if (!waters.length && !evidence.removed.length && !outside.length) return;
  const section=el('section',null,'cs-grid');
  section.append(el('h3','Structural waters'),
    el('p','All retained waters stay in the model by default. A site can have several labels. Inspect contacts anywhere in the structure before recording an exclusion.'));
  root.append(section);
  if (outside.length) {
    const omitted=el('details');
    omitted.append(el('summary',outside.length+' source waters outside this assembly'),el('p',outside.join(', ')));
    section.append(omitted);
  }
  if (!waters.length && !evidence.removed.length) return;
  const labels=Array.from(new Set(waters.flatMap(w=>w.labels))).sort();
  const label=options(ui,'Classification',[{value:'',label:'All classifications'},...labels.map(value=>({
      value,label:value.replaceAll('_',' ')
  }))],'',()=>reset());
  const extra=options(ui,'Also classified as',[{value:'',label:'Any additional label'},...labels.map(value=>({
      value,label:value.replaceAll('_',' ')
  }))],'',()=>reset());
  const search=ui.input('search','Residue ID or contact partner');
  search.setAttribute('aria-label','Find water');
  const matchBy=options(ui,'Match water filter',[
    {value:'any',label:'Water or partner ID contains'},
    {value:'water',label:'Water ID contains'},
    {value:'exact',label:'Water ID equals'},
    {value:'partner',label:'Contact partner ID equals'},
    {value:'network',label:'Network ID equals'}
  ],'any',()=>reset());
  const distance=ui.numberInput();
  distance.min=0;
  distance.step='any';
  distance.setAttribute('aria-label','Optional maximum site distance in angstroms');
  distance.disabled=!waters.some(w=>w.site_distance_angstrom!=null);
  const reason=ui.input('text','Required for each decision');
  reason.setAttribute('aria-label','Reason for the water decision');
  const actor=ui.input('text','Workbench user');
  actor.setAttribute('aria-label','Water reviewer');
  section.append(ui.row([ui.field('Classification',label),ui.field('Also classified as',extra)]),
    ui.row([ui.field('Match water filter',matchBy),ui.field('Find water',search),
    ui.field('Site distance up to (Å)',distance)]),
    ui.row([ui.field('Reviewer',actor),ui.field('Reason for the next edit',reason)]));
  const status=el('p');
  status.setAttribute('role','status');
  const count=el('span');
  const summary=el('p');
  const draft=el('details');
  const changeList=el('div');
  draft.append(el('summary','Review network changes in this draft'),changeList);
  function refreshNetworkDraft() {
    if (draft.open) changeList.replaceChildren(networkPreview(groups,[],choices(),api));
  }
  draft.addEventListener('toggle',refreshNetworkDraft);
  const bulkPreview=el('section',null,'cs-detail');
  bulkPreview.hidden=true;
  const details=el('section',null,'cs-detail');
  details.hidden=true;
  const page=table(['Water','Evidence','Occ.','Local ΔB','SASA (Å²)','Site (Å)','Decision']);
  const pageSize=25;
  let offset=0, pending=0, previousDecisions;
  const choices=()=>new Map((config().water_decisions || []).map(d=>[d.water_id,d]));
  const number=x=>x==null ? '—' : Number(x).toFixed(2);
  function matchesID(w) {
    const id=search.value.trim();
    if (!id) return true;
    if (matchBy.value==='exact') return w.id===id;
    if (matchBy.value==='network') return w.network_id===id;
    if (matchBy.value==='partner') return w.contacts.some(c=>c.residue===id);
    const includes=value=>value.toLowerCase().includes(id.toLowerCase());
    return includes(w.id) || (matchBy.value==='any' && w.contacts.some(c=>includes(c.residue)));
  }
  const match=()=>waters.filter(w=>
    (!label.value || w.labels.includes(label.value)) &&
    (!extra.value || w.labels.includes(extra.value)) &&
    matchesID(w) &&
    (!distance.value || (w.site_distance_angstrom!=null && w.site_distance_angstrom<=Number(distance.value))));
  function edit(ids,action,selection,override=false) {
    if (!ids.length) {status.textContent='No eligible water in this selection.';return;}
    if (action && !reason.value.trim()) {
      status.textContent='Enter a reason before changing a water decision.';
      reason.focus();
      return;
    }
    const changes=choices();
    for (const id of ids) {
      if (!action) changes.delete(id);
      else changes.set(id,{water_id:id,action,reason:reason.value.trim(),selection:selection || null,
        actor:actor.value.trim() || 'workbench user',override_protection:override,
        evidence_sha256:action==='remove'?evidence.waters[id]?.evidence_sha256:null});
    }
    update({water_decisions:Array.from(changes.values())});
    const verb={retain:'Retaining',protect:'Protecting',remove:'Removing',restore:'Restoring'};
    status.textContent=action ? verb[action]+' '+ids.length+(ids.length===1?' water':' waters')+' in this draft.' : 'Cleared the selected decision.';
    draw();
  }
  function bulk(action) {
    if (!distance.checkValidity()) {distance.reportValidity();return;}
    const previous=choices();
    const selected=bulkWaterCandidates(match(),previous);
    const filter=JSON.stringify({label:label.value || null,also:extra.value || null,contact:search.value.trim() || null,
      match_by:matchBy.value,
      maximum_angstrom:distance.value ? Number(distance.value) : null});
    if (action==='remove' && !label.value && !extra.value && !search.value.trim() && !distance.value) {
      status.textContent='Choose a filter first. Protected waters and earlier decisions are always excluded from bulk edits.';
      return;
    }
    const ids=selected.map(w=>w.id);
    if (!ids.length) {status.textContent='No eligible matches. Existing decisions and protected waters are excluded.';return;}
    const networks=new Map();
    for (const water of selected) {
      if (!water.network_id) continue;
      const item=networks.get(water.network_id) || {count:0,total:water.network_size};
      item.count++;
      networks.set(water.network_id,item);
    }
    const affected=Array.from(networks,([name,counts])=>name+' ('+counts.count+' of '+counts.total+')');
    bulkPreview.hidden=false;
    bulkPreview.replaceChildren(el('h4',ids.length+(ids.length===1?' site':' sites')+' to '+action),
      el('p','Affected water networks · '+(affected.join(', ') || 'None')),
      ...(action==='remove' ? [networkPreview(groups,ids,previous,api)] : []),
      el('p',ids.join(', ')),button('Apply to '+ids.length+(ids.length===1?' site':' sites'),()=>edit(ids,action,filter)),
      button('Cancel',()=>{bulkPreview.hidden=true;}));
    bulkPreview.scrollIntoView({block:'nearest'});
  }
  const buttons=el('div',null,'cs-inline');
  const previous=button('Previous',()=>{offset=Math.max(0,offset-pageSize);draw();});
  const next=button('Next',()=>{offset+=pageSize;draw();});
  buttons.append(button('Preview retention',()=>bulk('retain')),button('Preview removals',()=>bulk('remove')),
                 previous,count,next);
  function draw() {
    bulkPreview.hidden=true;
    const fingerprint=JSON.stringify(config().water_decisions || []);
    if (fingerprint!==previousDecisions) {
      previousDecisions=fingerprint;
      pending++;
      details.hidden=true;
      details.replaceChildren();
      draft.hidden=!(config().water_decisions || []).some(d=>d.action==='remove');
      refreshNetworkDraft();
    }
    const selected=match(), changes=choices();
    if (offset>=selected.length) offset=0;
    count.textContent=selected.length ? (offset+1)+'–'+Math.min(offset+pageSize,selected.length)+' of '+selected.length : 'No matches';
    previous.disabled=!offset;
    next.disabled=offset+pageSize>=selected.length;
    summary.textContent=waterDecisionSummary(waters,changes);
    page.body.replaceChildren();
    for (const water of selected.slice(offset,offset+pageSize)) {
      const current=changes.get(water.id);
      const action=el('div',null,'cs-grid');
      if (current) action.append(el('span',current.action+' · '+current.reason),
        button('Clear',()=>edit([water.id],null)));
      const actions=el('div',null,'cs-inline');
      actions.append(button('Retain',()=>edit([water.id],'retain')),button('Protect',()=>edit([water.id],'protect')));
      if (!water.protected && current?.action!=='protect') actions.append(button('Remove',()=>edit([water.id],'remove')));
      else if (water.protected) actions.append(button('Review protection',()=>show(water)));
      action.append(actions);
      page.row(button(water.id,()=>show(water)),(water.protected?'Protected · ':water.manually_retained?'Retained manually · ':'')+water.labels.join(', ').replaceAll('_',' '),
        number(water.occupancy),number(water.local_b?.difference),number(water.exposure?.oxygen_area_angstrom2),
        number(water.site_distance_angstrom),action);
    }
    removed.body.replaceChildren();
    for (const id of evidence.removed) {
      const restored=changes.get(id)?.action==='restore';
      const archived=evidence.historical?.[id];
      const last=actions.get(id)?.at(-1);
      removed.row(archived?button(id,()=>show(archived,true)):id,
        last ? last.scope+' · '+last.actor+' · '+last.reason : '—',
        button(restored ? 'Undo restore' : 'Restore',()=>edit([id],restored?null:'restore')));
    }
  }
  function reset() {offset=0;status.textContent='';draw();}
  function show(water,historical=false) {
    const local=++pending;
    details.hidden=false;
    const close=button('Close',()=>{details.hidden=true;details.replaceChildren();pending++;});
    details.replaceChildren(el('h4',water.id+' · '+water.contacts.length+' recorded contacts'),close);
    if (historical) {
      details.append(el('p','Removed site. These measurements and contacts describe the revision before removal. Restoration will recheck the current environment.'));
    }
    if (actions.has(water.id)) {
      const timeline=table(['Scope','Action','Reviewer','Reason','Selection','Rules']);
      for (const item of actions.get(water.id)) {
        timeline.row(item.scope,item.action+(item.override_protection?' · override':''),item.actor,
          item.reason,item.selection || 'Individual',item.rule_version);
      }
      details.append(timeline.wrap);
    }
    if (water.direct_access) {
      const clear=water.direct_access.clear_paths;
      const total=evidence.rules.direct_access.directions;
      details.append(el('p',clear==null ? 'Unknown probe access' :
        clear+' of '+total+' straight probe paths open. '+evidence.rules.direct_access.limitation));
    }
    if (water.source_density) {
      const site=water.source_density;
      const readings=[['2Fo–Fc',site.map_2fo_fc],['Fo–Fc',site.map_fo_fc]]
        .filter(([,v])=>v!=null).map(([k,v])=>k+' '+number(v)+' RMS');
      details.append(el('p','Deposited oxygen density · '+(readings.join(' · ') || 'Unassessed')));
      if (site.position_changed) details.append(el('p','The current oxygen position differs from the sampled source position.'));
    }
    if (water.source_validation?.length) {
      const rows=table(['Alternative','RSCC','RSR','RSRZ','EDIAm','Mean occupancy']);
      for (const group of water.source_validation) {
        const m=group.measurements;
        rows.row(group.altloc || 'Shared',number(m.rscc),number(m.rsr),number(m.rsrz),number(m.EDIAm),number(m.avgoccu));
      }
      details.append(el('p','wwPDB validation of the deposited water'),rows.wrap);
    }
    const contacts=table(['Partner','Atom ID','Type','Evidence','Distance (Å)']);
    for (const c of water.contacts) contacts.row([c.partner_kind,c.residue].filter(Boolean).join(' · '),
      [c.partner_atom,c.atom].filter(Boolean).join(' · '),c.kind.replaceAll('_',' '),
      c.directional_evidence?.length ? c.directional_evidence.map(d=>number(d.angle_degrees)+'°').join(', ') : c.basis?.replaceAll('_',' ') || 'Geometry',
      number(c.distance_angstrom));
    details.append(contacts.wrap);
    const directions=water.contacts.flatMap(c=>c.directional_evidence || []);
    if (directions.length) {
      const rows=table(['Water role','Donor','H site','Origin','Acceptor','D–H···A (°)']);
      for (const d of directions) {
        rows.row(d.donor===water.oxygen_id?'Donor':'Acceptor',d.donor,
          (d.isotope || 'H')+' · '+d.hydrogen,d.hydrogen_origin,d.acceptor,number(d.angle_degrees));
      }
      details.append(el('h4','Directional evidence'),rows.wrap);
      if (water.directional_pairs?.length) {
        const pairs=table(['Contact pair','First partner','Second partner','Distinct H sites']);
        for (const p of water.directional_pairs) {
          pairs.row(p.kind,...p.partners,p.directions.map(d=>d.hydrogen).join(' · '));
        }
        details.append(pairs.wrap);
      }
      const scope=evidence.rules.directional_geometry?.scope;
      if (scope) details.append(el('p',scope));
    }
    if (historical && water.network_id) {
      details.append(el('p','Network at removal · '+water.network_id+' · '+water.network_size+' sites'));
    } else if (water.network_id) {
      const members=waters.filter(w=>w.network_id===water.network_id).map(w=>w.id);
      const network=el('details');
      network.append(el('summary','Water network · '+members.length+' candidate sites'),el('p',members.join(', ')));
      const group=groups.get(water.network_id);
      const adjacent=el('div',null,'cs-inline');
      for (const id of group.edges.get(water.id)) {
        adjacent.append(button('Inspect '+id,()=>show(evidence.waters[id])));
      }
      const compare=el('details');
      compare.append(el('summary','Preview this network without '+water.id));
      compare.addEventListener('toggle',()=>{
        if (compare.open && compare.childElementCount===1) {
          const scope=new Map([[group.id,group]]);
          compare.append(networkPreview(scope,[water.id],choices(),api));
        }
      });
      network.append(adjacent,compare);
      details.append(network);
    }
    if (water.protected && !historical) {
      const override=ui.checkbox(false);
      const warning=el('label');
      warning.append(override,document.createTextNode(' I have reviewed this protected site and its coordination.'));
      const exclusion=button('Remove protected '+water.id,()=>{
        if (override.checked) edit([water.id],'remove',null,true);
      });
      exclusion.disabled=true;
      override.onchange=()=>{exclusion.disabled=!override.checked;};
      details.append(warning,exclusion);
    }
    const view=button(historical?'Preview archived water in Mol*':'Inspect contacts in Mol*',async()=>{
      view.disabled=true;
      try {
        const data=await context().apiGet('/api/v1/ext/structure/review/'+encodeURIComponent(source)+
          '?water_id='+encodeURIComponent(water.id),{signal:context().signal});
        if (local!==pending || context().signal.aborted) return;
        if (data.water_id!==water.id || data.evidence_sha256!==water.evidence_sha256 ||
            data.historical!==historical) throw new Error('Water evidence changed. Open the result again.');
        if (data.absent_partners.length) details.append(el('p','Other excluded partners · '+data.absent_partners.join(', ')));
        const frame=api.environmentFrame(data,'Water environment '+water.id);
        details.append(frame);
        frame.scrollIntoView({block:'start'});
      } catch(error) {
        if (local===pending && !context().signal.aborted) {
          details.append(el('p',error.message));
          view.disabled=false;
        }
      }
    });
    details.append(view);
    details.scrollIntoView({block:'nearest'});
  }
  const removed=table(['Removed water','Prior decision','Restore this site']);
  search.oninput=reset;
  distance.oninput=reset;
  section.append(buttons,status,summary,draft,bulkPreview,page.wrap,details);
  if (evidence.removed.length) section.append(el('h4','Previously removed'),removed.wrap);
  api.refreshWaters=()=>{
    if (previousDecisions!==JSON.stringify(config().water_decisions || [])) draw();
  };
  draw();
}
