/** Read-only projections of a worker's inspection. Opening one never edits the draft. */

function selectionKey(plan={}) {
  const entries = value => Object.entries(value || {}).sort(([a],[b])=>a.localeCompare(b));
  return JSON.stringify([plan.model_number ?? null, plan.assembly ?? null, plan.chains || [],
    entries(plan.alternatives),entries(plan.exclude),plan.reference_ligand ?? null]);
}

function equalValue(a,b) {
  if (a===b) return true;
  if (a==null || b==null || typeof a!=='object' || typeof b!=='object' ||
      Array.isArray(a)!==Array.isArray(b)) return false;
  const keys=Object.keys(a);
  return keys.length===Object.keys(b).length && keys.every(k=>Object.hasOwn(b,k) && equalValue(a[k],b[k]));
}

export function siteInspector(report,api,data) {
  const {el,button,table,environmentFrame,source,context,config} = api;
  const {site_review:review, chemistry_fields:chemistryFields, source_fields:sourceFields}=data;
  const available=new Set(review?.residues || []);
  const parents=new Map(Object.entries(review?.atom_parents || {}));
  const controls=new Map();
  const panel=el('section',null,'cs-detail');
  panel.setAttribute('aria-label','Inspected environment');
  const key=selectionKey(report.selection);
  const changed=()=>{
    const current=config();
    const prepare=context().toolId==='structure/prepare';
    const model=context().toolId==='structure/model';
    const evidence=Object.entries(sourceFields || {}).filter(([key])=>!model ||
      ['input_path','source_record','prediction_metadata_path','pae_path'].includes(key));
    const changes=[];
    if (selectionKey(current.selection)!==key) changes.push('selection');
    if (current.expected_sha256!==report.source_sha256 || current.source_kind!==report.source_kind ||
        (prepare && current.inspection_path!==data.inspection_path) ||
        evidence.some(([k,v])=>(current[k] || null)!==v)) {
      changes.push('source evidence');
    }
    if (model) {
      if (report.chemistry?.reconstruction?.length) changes.push('rebuilt atoms in the inspection preview');
      return changes;
    }
    if (Boolean(current.reconstruct_missing_atoms)!==Boolean(chemistryFields?.reconstruct_missing_atoms) ||
        (chemistryFields && (Object.entries(chemistryFields).some(([name,value])=>!equalValue(value,current[name])) ||
        ['ligand_sdf','ccd_path','cofactor_paths'].some(name=>!chemistryFields[name] && current[name]?.length)))) {
      changes.push('chemistry');
    }
    if (Number(current.ph)!==report.ph) changes.push('pH');
    if (Boolean(current.predict_pka)!==Boolean(report.predict_pka)) changes.push('pKa prediction');
    if (Boolean(current.exposure)!==Boolean(report.exposure)) changes.push('water exposure');
    if (prepare && !equalValue(current.review_groups || {},report.review_groups || {})) changes.push('review groups');
    return changes;
  };
  const matches=()=>!changed().length;
  let token=0;
  let active;
  function close() {
    ++token;
    panel.replaceChildren();
    panel.remove();
    active?.setAttribute('aria-expanded','false');
    active=null;
  }
  function link(id,title=id) {
    if (!available.has(parents.get(id) || id)) return el('span',title);
    const control=button(title,()=>show(id,control));
    control.setAttribute('aria-label','Inspect site '+id);
    control.setAttribute('aria-expanded','false');
    return control;
  }
  function lookup(root) {
    if (!available.size) return;
    const section=el('details');
    const field=api.ui.input('search','Residue ID, name, segment or exact atom ID');
    field.setAttribute('aria-label','Find inspected residue or atom');
    const matches=el('div',null,'cs-inline');
    const info=el('p');
    info.setAttribute('role','status');
    const options=report.residues.filter(r=>available.has(r.uid));
    const render=()=>{
      if (matches.contains(active)) close();
      matches.replaceChildren();
      const value=field.value.trim();
      if (!value) {
        info.textContent=available.size+' residue environments available. Water contacts have a separate review table.';
        return;
      }
      if (parents.has(value)) {
        info.textContent='Inspected atom in '+parents.get(value);
        matches.append(link(value));
        return;
      }
      const needle=value.toLowerCase();
      const rows=available.has(value) ? options.filter(r=>r.uid===value) :
        options.filter(r=>[r.name+' '+r.uid, r.segment, r.label_seq && r.label_chain+':'+r.label_seq]
          .some(s=>s && s.toLowerCase().includes(needle)));
      info.textContent=rows.length>20?'Showing the first 20 of '+rows.length+' residues. Refine the search.':
        rows.length?'Select a residue to see its local environment.':'No matching inspected residue or atom.';
      for (const r of rows.slice(0,20)) {
        matches.append(link(r.uid,r.name+' '+r.uid+(r.segment?' · '+r.segment:'')));
      }
    };
    field.oninput=render;
    section.append(el('summary','Find an inspected site'),api.ui.field('Residue or atom',field),info,matches);
    render();
    root.append(section);
  }
  function actions(id,anchor) {
    const actions=el('div',null,'cs-inline');
    actions.append(button('Close environment',()=>{
      close();
      anchor.focus();
    }));
    if (controls.has(id)) {
      actions.append(button('Review assignment for '+id,()=>{
        controls.get(id).scrollIntoView({block:'center'});
        controls.get(id).focus();
      }));
    }
    return actions;
  }
  function invalidate() {
    if (!active || matches()) return;
    ++token;
    panel.replaceChildren(el('p','The draft changed. Run inspection again to review this environment.'),
      actions(null,active));
  }
  async function show(id,clicked) {
    if (active===clicked && panel.isConnected) {close();return;}
    const anchor=panel.contains(clicked) ? active : clicked;
    close();
    active=anchor;
    active.setAttribute('aria-expanded','true');
    const sequence=token;
    const container=anchor.closest('.cs-scroll') || anchor;
    container.after(panel);
    panel.append(el('p','Loading the inspected observations…'));
    if (!matches()) {invalidate();return;}
    const signal=context().signal;
    try {
      const data=await context().apiGet('/api/v1/ext/structure/review/'+encodeURIComponent(source)+
        '?site_id='+encodeURIComponent(id),{signal});
      if (signal.aborted || sequence!==token || !panel.isConnected) return;
      if (!matches()) {invalidate();return;}
      if (data.review_sha256!==report.review_sha256 || data.focus_id!==id) {
        throw new Error('The inspected revision changed. Reopen the source result.');
      }
      const title=data.name+' '+data.residue;
      const status=el('div',null,'cs-inline');
      status.append(el('h3',title),actions(data.residue,anchor));
      const residue=data.identity;
      const fields=[
        'Author '+(residue.auth_chain || '(blank)')+':'+residue.number+residue.insertion,
        'Label '+residue.label_chain+(residue.label_seq ? ':'+residue.label_seq : ''),
        residue.entity && 'Entity '+residue.entity,
        residue.segment && 'Segment '+residue.segment,
        residue.operator && 'Operator '+residue.operator,
        residue.source_plddt!=null && 'Source pLDDT '+residue.source_plddt.toFixed(2)
      ];
      status.append(el('span',fields.filter(Boolean).join(' · ')));
      const bField=report.source_kind==='experimental' ? 'B (Å²)' : 'Input B field';
      const listing=table(['Site','Source ID','Atom','Alt','Element','Occ.',bField,'Origin']);
      for (const site of data.sites) {
        const cell=site.uid===id ? el('strong',site.uid) : link(site.uid);
        listing.row(cell,site.source_id,site.name,site.alt || '—',site.element,site.occupancy,site.b_iso,site.origin);
      }
      const neighbors=table(['Residue','Closest pair','Distance (Å)']);
      const atom=(name,alt)=>alt ? name+' ['+alt+']' : name;
      for (const p of data.partners) {
        neighbors.row(link(p.residue,p.name+' '+p.residue),
          atom(p.from,p.from_alt)+' · '+atom(p.to,p.to_alt),p.distance_angstrom.toFixed(2));
      }
      const observations=el('details');
      observations.open=!!data.atom;
      observations.append(el('summary',data.sites.length+' inspected atoms'),listing.wrap);
      const info=el('div',null,'cs-grid');
      info.append(observations,el('p',data.partners.length+' neighbours within '+data.radius_angstrom+
        ' Å in the inspected coordinates. Closest heavy atoms only. Alternative sites can be mutually exclusive.'),neighbors.wrap);
      const scene=el('div',null,'cs-site');
      scene.append(environmentFrame(data,'Site environment '+id),info);
      panel.replaceChildren(status,scene);
      panel.scrollIntoView({block:'nearest'});
    } catch(error) {
      if (signal.aborted || token!==sequence) return;
      panel.replaceChildren(el('p','Environment unavailable. '+error.message),actions(null,anchor));
    }
  }
  return {link,lookup,controls,invalidate,close,parents,changed};
}

export function chemistryReview(root,report,api) {
  const {el,sites,table}=api;
  const preview=report.chemistry;
  const status=el('p');
  status.setAttribute('role','status');
  const details=el('details',null,'cs-diagnostics');
  root.append(status,details);
  const update=()=>{
    const changes=sites.changed();
    const valid=!changes.length;
    details.hidden=!preview || !valid;
    status.hidden=valid;
    status.textContent=valid ? '' : 'Changed since inspection · '+changes.join(', ')+
        '. Restore the inspected values or inspect again before making new decisions.';
    if (api.decisions) api.decisions.hidden=!valid;
  };
  update();
  if (!preview) return update;
  const graphs=[preview.ligand,...Object.values(preview.cofactors)].filter(Boolean);
  const additions=preview.reconstruction;
  const count=(n,label)=>n+' '+label+(n===1?'':'s');
  details.append(el('summary','Reviewed chemistry · '+count(graphs.length,'component graph')+
    ' · '+count(additions.length,'rebuilt atom')));
  if (additions.length) {
    const built=table(['Residue','Atom','Element','Site','Position (Å)']);
    for (const {residue,site} of additions) {
      built.row(sites.link(residue),site.name,site.element,sites.link(site.uid),
        site.xyz.map(n=>n.toFixed(3)).join(', '));
    }
    details.append(el('p','Reusing these PDBFixer coordinates preserves the inspected frame.'),built.wrap);
  }
  const names=new Map(report.residues.map(r=>[r.uid,r.name]));
  for (const graph of graphs) {
    const header=el('div',null,'cs-inline');
    const role=graph===preview.ligand ? 'Reference ligand' : 'Cofactor';
    header.append(el('strong',role),sites.link(graph.residue,names.get(graph.residue)+' '+graph.residue),
      el('span',graph.source.toUpperCase()+' · formal charge '+graph.formal_charge));
    const formula=el('code',graph.smiles);
    const mapping=el('details');
    const ids=new Map(Object.entries(graph.atom_map).map(([site,index])=>[index,site]));
    mapping.append(el('summary',ids.size+' mapped atoms · '+graph.bonds.length+' bonds · '+
      graph.sdf_only_hydrogens+' hydrogens only in SDF'));
    mapping.addEventListener('toggle',()=>{
      if (!mapping.open || mapping.querySelector('table')) return;
      const bonds=table(['SDF index','Site','Bond order','SDF index','Site']);
      const site=index=>ids.has(index) ? sites.link(ids.get(index)) : 'SDF only';
      for (const [i,j,order] of graph.bonds) bonds.row(i,site(i),order,j,site(j));
      mapping.append(el('p','Indices start at zero. Site links open the inspected coordinates.'),bonds.wrap);
    });
    details.append(header,formula,mapping);
  }
  return update;
}

export function findings(root,report,api) {
  const {el,table,button,ui,options,sites}=api;
  const levels=['error','review','warning','info'];
  const ordered=[...report.issues].sort((a,b)=>levels.indexOf(a.severity)-levels.indexOf(b.severity));
  const count=ordered.filter(i=>i.severity==='review'||i.severity==='error').length;
  const diagnostics=el('details',null,'cs-diagnostics');
  diagnostics.open=ordered.some(i=>i.severity==='error'||(i.severity==='review'&&i.code!=='histidine_tautomer'));
  diagnostics.append(el('summary','Findings · '+count+' to review · '+(ordered.length-count)+' advisory'));
  const search=ui.input('search','Residue, atom, code or text');
  search.setAttribute('aria-label','Find an issue');
  const select=options(ui,'Finding level',[{label:'All levels',value:''},...levels],'',reset);
  const issues=table(['Level','Finding','Affected sites','Review']);
  const toolbar=el('div',null,'cs-inline');
  const status=el('span');
  status.setAttribute('role','status');
  const previous=button('Previous findings',()=>{offset-=size;draw();});
  const next=button('More findings',()=>{offset+=size;draw();});
  const size=20;
  let offset=0;
  const indexed=ordered.map(row=>{
    const guidance=report.issue_guidance?.[row.severity+'/'+row.code];
    const text=[row.message,row.code,guidance?.impact,guidance?.action,...row.ids,...row.ids.map(id=>sites.parents.get(id))];
    return {row,guidance,text:text.join(' ').toLowerCase()};
  });
  function draw() {
    sites.close();
    const query=search.value.trim().toLowerCase();
    const all=indexed.filter(({row,text})=>(!select.value || row.severity===select.value) && text.includes(query));
    issues.body.replaceChildren();
    for (const {row,guidance} of all.slice(offset,offset+size)) {
      const targets=el('div',null,'cs-inline');
      for (const id of row.ids) targets.append(sites.link(id));
      const message=el('div');
      message.append(el('div',row.message),el('small',row.code));
      const review=el('div');
      if (guidance) review.append(el('strong',guidance.impact),el('div',guidance.action));
      issues.row(row.severity,message,targets,review);
    }
    status.textContent=all.length ? (offset+1)+'–'+Math.min(all.length,offset+size)+' of '+all.length : 'No matching findings';
    previous.disabled=!offset;
    next.disabled=offset+size>=all.length;
  }
  function reset() {offset=0;draw();}
  search.oninput=reset;
  toolbar.append(ui.field('Find an issue',search),ui.field('Level',select),previous,next,status);
  diagnostics.append(toolbar,issues.wrap);
  root.append(diagnostics);
  draw();
}
