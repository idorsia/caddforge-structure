/** Modelling always starts from the inspected selection and an explicit task. */
export function taskState(config, request) {
  const loop=config.loop;
  const sidechains=config.sidechains || [];
  if (config.homology || (loop && sidechains.length)) return 'occupied';
  if (!loop && !sidechains.length) {
    // Never attach a guide from an earlier study to a new gap.
    if (config.guide || config.guide_path || config.guide_record ||
        config.guide_metadata_path || config.guide_pae_path) return 'occupied';
    return 'available';
  }
  if (config.chain!==request.chain) return 'occupied';
  if (loop && request.loop &&
      ['left','right','sequence'].every(k=>loop[k]===request.loop[k])) return 'selected';
  if (sidechains.length && sidechains.length===request.sidechains?.length &&
      request.sidechains.every(id=>sidechains.includes(id))) return 'selected';
  return 'occupied';
}

export function modellingEditor(root,report,api,native) {
  const {el,table,button,sites,config,update}=api;
  const options=report?.modelling_options;
  const advanced=el('details',null,'cs-detail');
  advanced.append(el('summary','Direct configuration and homology alignment'));
  const controls=[];
  const state=el('p');
  state.setAttribute('role','status');
  function choice(label,request) {
    const action=button(label,()=>{
      if (sites.changed().length) return;
      const current=taskState(config(),request);
      if (current==='available') update(request);
      if (current==='selected') update(request.loop ? {loop:null} : {sidechains:[]});
    });
    controls.push({label,action,request});
    return action;
  }

  function draw(row) {
    const body=el('section',null,'cs-detail');
    body.append(el('h4','Chain '+row.chain+(row.label_chain && row.label_chain!==row.chain ?
                ' · label '+row.label_chain : '')));
    if (row.blocked) {
      body.append(el('p',row.blocked));
      return body;
    }
    if (row.loops.length) {
      const list=table(['Observed anchors','Missing label positions','Sequence','Nearest anchor to ligand (Å)','Action']);
      for (const task of row.loops) {
        const {left,right,sequence}=task.request;
        const ends=el('div',null,'cs-inline');
        ends.append(sites.link(left),el('span','to'),sites.link(right));
        const span=task.first===task.last ? task.first : task.first+'–'+task.last;
        const pick=task.blocked || choice('Use loop '+left+' to '+right,{chain:row.chain,loop:task.request});
        list.row(ends,span,sequence,task.distance_angstrom?.toFixed(2),pick);
      }
      body.append(list.wrap,el('p','Only flanking atoms have observed coordinates. Select one internal gap per study.'));
    } else if (row.sidechains.length) {
      const list=table(['Site','Component','Missing heavy atoms']);
      const ids=row.sidechains.map(r=>r.uid);
      for (const r of row.sidechains) list.row(sites.link(r.uid),r.component,r.missing.join(', '));
      body.append(list.wrap,choice('Model '+ids.length+' missing side chain'+(ids.length===1?'':'s')+' on '+row.chain,
        {chain:row.chain,sidechains:ids}));
    } else {
      const sequence=el('details');
      sequence.append(el('summary','Observed template sequence · '+row.template_sequence.length+' residues'),
        el('code',row.template_sequence,'cs-sequence'));
      body.append(el('p','No eligible internal gap or missing side chain. For homology modelling, supply the reviewed alignment below.'),sequence);
    }
    return body;
  }

  if (options) {
    root.append(el('h3','Choose a modelling task'));
    if (options.blocked) root.append(el('p',options.blocked));
    else {
      root.append(el('p','Inspect each anchor or incomplete residue. ProMod3 proposes a separate model. Keep the original structure for comparison.'),state);
      for (const chain of options.chains) root.append(draw(chain));
      if (!options.chains.length) root.append(el('p','No polymer chains in this selection.'));
    }
  }
  advanced.open=controls.length===0;
  root.append(advanced);
  advanced.append(el('p','Choose a chain and specify one internal loop, a list of incomplete side chains or an aligned template and target.'));
  for (const field of ['chain','loop','sidechains','homology']) native(field,advanced);
  if (!controls.length) return;
  api.refreshModelling=()=>{
    const changed=sites.changed();
    let message='No modelling task selected.';
    let occupied=false;
    let selected=false;
    for (const {action,request,label} of controls) {
      const status=taskState(config(),request);
      action.disabled=changed.length>0 || status==='occupied';
      action.textContent=status==='selected' ? 'Clear selection' : label;
      if (status==='selected') {
        message='Selected · '+label;
        selected=true;
      }
      if (status==='occupied') occupied=true;
    }
    if (occupied && !selected) message='The draft already contains a task or guide. Review the direct settings before choosing another.';
    if (changed.length) message='Inspection no longer matches this draft. Review '+changed.join(', ')+' before selecting a task.';
    state.textContent=message;
  };
  api.refreshModelling();
}
