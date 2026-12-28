/** Structure-specific decisions in Workbench setup. All scientific edits go through the draft. */
import { environmentPreview } from './scenes.js';
import { waterEditor } from './waters.js';
import { hypothesesEditor } from './microstates.js';
import { hydroxylEditor } from './hydroxyl.js';
import { chemistryReview, findings, siteInspector } from './sites.js';
import { groupEditor } from './groups.js';
import { downloadEditor } from './download.js';
import { modellingEditor } from './modelling.js';

const states = {
  HIS: ['HID', 'HIE', 'HIP', 'HIN'], LYS: ['LYS', 'LYN'], ASP: ['ASP', 'ASH'],
  GLU: ['GLU', 'GLH'], CYS: ['CYS', 'CYM', 'CYX'],
};
const describe = { HID: 'HID · ND1', HIE: 'HIE · NE2', HIP: 'HIP · both (+1)', HIN: 'HIN · neither (−1)' };

function el(tag, content, className) {
  const node = document.createElement(tag);
  if (content != null) node.textContent = content;
  if (className) node.className = className;
  return node;
}

function button(title, handler) {
  const node = el('button', title, 'btn');
  node.type = 'button';
  node.addEventListener('click', handler);
  return node;
}

function options(ui, label, entries, current, change) {
  const control = ui.select(entries.map(e => typeof e === 'string' ? {label:e, value:e} : e));
  control.setAttribute('aria-label', label);
  control.value = current ?? '';
  control.onchange = () => change(control.value);
  return control;
}

function table(headings) {
  const wrap = el('div', null, 'cs-scroll');
  const table = el('table');
  const head = table.createTHead().insertRow();
  for (const heading of headings) {
    const column = el('th', heading);
    column.scope = 'col';
    head.append(column);
  }
  const body = table.createTBody();
  wrap.append(table);
  return {wrap, body, row(...values) {
    const tr = body.insertRow();
    for (const v of values) {
      const cell = tr.insertCell();
      if (v instanceof Node) cell.append(v);
      else cell.textContent = String(v ?? '—');
    }
  }};
}

function alternateLabel(opt) {
  const occ=opt.occupancy_range;
  const range=!occ ? 'unknown' : occ[0]===occ[1] ? occ[0] : occ.join('–');
  return opt.label+' · '+opt.sites+(opt.sites===1?' site':' sites')+' · occupancy '+range+
    (opt.complete ? '' : ' · incomplete or ambiguous');
}

function variantEditor(controls,group,byId,plan,choose,api) {
  const {ui,sites}=api;
  const panel=el('section',null,'cs-detail');
  const members=group.members.map(row=>row.uid);
  const names=group.members.map(row=>row.name).join(' / ');
  panel.append(el('h4','Alternative residues · '+names));
  const identities=el('div',null,'cs-inline');
  for (const row of group.members) identities.append(sites.link(row.uid,row.name+' '+row.uid));
  panel.append(identities);
  controls.append(panel);
  if (!group.resolvable) {
    panel.append(el('p','This position has conflicting or shared observations. Review the source before using this chain.'));
    return ()=>{panel.hidden=!!plan().chains?.length && !plan().chains.includes(group.chain);};
  }
  const choices=group.members.flatMap(row=>
    byId.get(row.uid).options.map(opt=>({uid:row.uid,alt:opt.label,complete:opt.complete,
      label:row.name+' · '+alternateLabel(opt)})));
  const status=el('p');
  status.setAttribute('role','status');
  const pending=()=>{status.textContent='Use Set choice to update the draft before inspecting again.';};
  const choice=options(ui,'Retain residue at '+members[0],
    [{value:'',label:'Choose identity and conformation'},...choices.map((row,i)=>({value:String(i),label:row.label}))],
    '',pending);
  choices.forEach((opt,i)=>{choice.options[i+1].disabled=!opt.complete;});
  const reason=ui.input('text','Reason for excluding the other identities');
  reason.setAttribute('aria-label','Variant reason at '+members[0]);
  reason.oninput=pending;
  const refresh=()=>{
    panel.hidden=!!plan().chains?.length && !plan().chains.includes(group.chain);
    const selected=members.filter(id=>!plan().exclude?.[id]);
    const keep=selected.length===1 ? selected[0] : null;
    const current=choices.findIndex(row=>row.uid===keep && row.alt===plan().alternatives?.[keep]);
    choice.value=current<0?'':String(current);
    const reasons=new Set(members.filter(id=>id!==keep).map(id=>plan().exclude?.[id]));
    reason.value=keep && reasons.size===1 ? [...reasons][0] || '' : '';
    status.textContent=current<0?'Select one residue and conformation.':'In draft · '+keep+' · '+choices[current].alt;
  };
  function setChoice(keep) {
    const alternatives={...plan().alternatives},exclude={...plan().exclude};
    for (const id of members) {
      delete alternatives[id];
      delete exclude[id];
      if (keep && keep.uid!==id) exclude[id]=reason.value.trim();
    }
    if (keep) alternatives[keep.uid]=keep.alt;
    choose({alternatives,exclude});
    refresh();
  }
  const apply=button('Set choice',()=>{
    const keep=choices[choice.value];
    if (!keep?.complete) {status.textContent='Choose a complete residue conformation.';choice.focus();return;}
    if (!reason.value.trim()) {status.textContent='Record the reason for this choice.';reason.focus();return;}
    setChoice(keep);
  });
  panel.append(ui.row([ui.field('Retain',choice),ui.field('Reason',reason)]),
    ui.row([apply,button('Clear choice',()=>setChoice(null))]),status);
  return refresh;
}

function selection(panel, report, api) {
  const {ui,config,update}=api;
  const plan=()=>config().selection || {};
  const choose=patch=>update({selection:{...plan(),...patch}});
  const menu=report.selection_choices;
  const chains=menu?.polymer_chains || report.selected.polymer_chains;
  const components=menu?.components || report.residues.filter(r=>r.kind==='component');
  const variants=menu?.polymer_variants || [];
  const members=new Set(variants.flatMap(group=>group.members.map(r=>r.uid)));
  const allAlternates=menu?.alternatives || report.residues.filter(r=>r.alternatives.length);
  const alternates=allAlternates.filter(r=>!members.has(r.uid));
  const byId=new Map(allAlternates.map(r=>[r.uid,r]));
  const syncAlternate=[];
  const notice=el('p');
  notice.setAttribute('role','status');
  const controls=el('div',null,'cs-grid');
  const sync=[];
  const frame=plan=>[plan.assembly || 'deposited',Number(plan.model_number ?? report.models[0])];
  const changeFrame=patch=>{
    const previous=frame(plan());
    const next=frame({...plan(),...patch});
    if (previous.every((v,i)=>v===next[i])) {
      choose(patch);
      return;
    }
    api.sites.close();
    update({
      selection:{...plan(),chains:[],alternatives:{},reference_ligand:null,exclude:{},...patch},
      review_groups:{}
    });
    for (const refresh of sync) refresh();
    notice.textContent='Earlier component choices and review groups have been cleared. Check ligand and cofactor inputs for this frame.';
  };
  const none={value:'',label:'Choose explicitly'};
  const model=options(ui,'Model',[none,...report.models.map(String)],plan().model_number,
    value=>changeFrame({model_number:value ? Number(value) : null}));
  const assemblies=menu?.preexpanded ? [] : Object.entries(report.assemblies).map(([id,row])=>
    ({value:id,label:id+' · '+(row.description || 'assembly')}));
  const assembly=options(ui,'Assembly',[none,{value:'deposited',label:'Deposited coordinates'},...assemblies],
    plan().assembly,value=>changeFrame({assembly:value || null}));
  const refresh=el('p','Run inspection again for the new coordinate frame.');
  panel.append(ui.row([ui.field('Model',model),ui.field('Assembly',assembly)]),refresh,notice,controls);
  function showFrame() {
    const [assemblyId,number]=frame(plan());
    const changed=assemblyId!==report.selected.assembly || number!==report.selected.model_number;
    refresh.hidden=!changed;
    controls.hidden=changed;
  }
  showFrame();
  for (const field of [model,assembly]) field.addEventListener('change',showFrame);
  const chainRow=el('div',null,'cs-inline');
  const checks=chains.map(id=>{
    const checked=()=>!plan().chains?.length || plan().chains.includes(id);
    const check=ui.checkbox(checked());
    sync.push(()=>{check.checked=checked();});
    const label=el('label');
    label.append(check,document.createTextNode(' Chain '+id));
    check.onchange=()=>{
      const selected=chains.filter((_,i)=>checks[i].checked);
      if (!selected.length) {
        check.checked=true;
        notice.textContent='Select at least one polymer chain. An empty list in the configuration means all chains.';
        return;
      }
      const alternatives={...plan().alternatives},exclude={...plan().exclude};
      for (const row of allAlternates) {
        if (row.polymer && !selected.includes(row.chain)) {
          delete alternatives[row.uid];
          if (members.has(row.uid)) delete exclude[row.uid];
        }
      }
      choose({chains:selected.length===chains.length ? [] : selected,alternatives,exclude});
      for (const refresh of syncAlternate) refresh();
    };
    chainRow.append(label);
    return check;
  });
  controls.append(chainRow);
  for (const group of variants) {
    syncAlternate.push(variantEditor(controls,group,byId,plan,choose,api));
  }
  if (components.length) {
    const ligand=options(ui,'Reference ligand',[{value:'',label:'No reference ligand'},...components.map(r=>
      ({value:r.uid,label:r.name+' · '+r.uid}))],plan().reference_ligand,
      value=>choose({reference_ligand:value || null}));
    sync.push(()=>{ligand.value=plan().reference_ligand || '';});
    controls.append(ui.field('Reference ligand',ligand));
    const list=table(['Component','Instance','Exclude with a reason']);
    for (const row of components) {
      const reason=ui.input('text','Leave blank to retain');
      reason.setAttribute('aria-label','Exclusion reason for '+row.uid);
      reason.value=plan().exclude?.[row.uid] || '';
      sync.push(()=>{reason.value=plan().exclude?.[row.uid] || '';});
      reason.onchange=()=>{
        const exclude={...plan().exclude},alternatives={...plan().alternatives};
        if (reason.value.trim()) {
          exclude[row.uid]=reason.value.trim();
          delete alternatives[row.uid];
        } else delete exclude[row.uid];
        choose({exclude,alternatives});
        for (const refresh of syncAlternate) refresh();
      };
      list.row(row.name,api.sites.link(row.uid),row.metal ? 'Metal protected' : reason);
    }
    controls.append(list.wrap);
  }
  if (alternates.length) {
    const list=table(['Residue','Instance','Coherent conformation']);
    for (const row of alternates) {
      const choices=row.options?.map(opt=>({value:opt.label,label:alternateLabel(opt)})) || row.alternatives;
      const control=options(ui,'Conformation of '+row.uid,[none,...choices],plan().alternatives?.[row.uid],value=>{
        const alternatives={...plan().alternatives};
        if (value) alternatives[row.uid]=value;
        else delete alternatives[row.uid];
        choose({alternatives});
      });
      row.options?.forEach((opt,i)=>{control.options[i+1].disabled=!opt.complete;});
      syncAlternate.push(()=>{
        control.value=plan().alternatives?.[row.uid] || '';
        control.disabled=!!plan().exclude?.[row.uid] ||
          !!(row.polymer && plan().chains?.length && !plan().chains.includes(row.chain));
      });
      list.row(row.name,api.sites.link(row.uid),control);
    }
    controls.append(list.wrap);
  }
  for (const refresh of syncAlternate) refresh();
  sync.push(...syncAlternate);
  const resetGroups=groupEditor(controls,report,api);
  if (resetGroups) sync.push(resetGroups);
}


function protonation(panel, report, api) {
  const {ui, config, update} = api;
  const predictions = report.prediction?.groups ?? [];
  const networks = report.prediction?.networks ?? [];
  const declared = Object.entries(report.review_groups ?? {});
  const coupled = new Set([...networks.flat(),...declared.flatMap(([,ids])=>ids)]);
  const bySite=new Map();
  for (const item of predictions) {
    if (!bySite.has(item.residue)) bySite.set(item.residue,[]);
    bySite.get(item.residue).push(item);
  }
  const needsReview = ([id, row]) => !row.state || row.review_reasons?.length > 0 ||
    coupled.has(id);
  const rows = Object.entries(report.states).sort((a,b) => Number(needsReview(b))-Number(needsReview(a)));
  const other = [...coupled].filter(id=>!report.states[id]);
  if (!rows.length && !other.length) return;
  const unresolved=el('span',null,'cs-badge');
  const heading=el('h3','Protein states');
  heading.append(unresolved);
  function recount() {
    const n=rows.filter(entry=>needsReview(entry) && !config().residue_states?.[entry[0]]).length+
      other.filter(id=>!config().coupled_site_reviews?.[id]?.trim()).length;
    unresolved.textContent=n ? n+' unresolved' : 'All assigned';
  }
  recount();
  panel.append(heading,el('p','Resolve histidines, coupled states and metal contacts. Predictions are evidence only. The worker checks each choice against observed atoms and links.'));
  if (report.isotopes) {
    panel.append(el('p', report.isotopes.exchange_pairs.length+' H/D pairs · '+
      report.isotopes.negative_occupancy.length+' signed isotope occupancies. '+report.isotopes.scope));
  }
  if (report.prediction?.isotope_projection) {
    panel.append(el('p','PROPKA used a private heavy-atom copy with no isotope correction. The original H/D sites remain in the structure.'));
  }
  const warnings = report.prediction?.engine_warnings || [];
  if (warnings.length) {
    const log = el('details');
    log.append(el('summary', 'Review '+warnings.length+' PROPKA diagnostics'));
    for (const warning of warnings) log.append(el('p', warning.source+' · '+warning.message));
    panel.append(log);
  }
  function group(title,ids) {
    const row=el('div',null,'cs-inline');
    row.append(el('strong',title));
    for (const id of ids) row.append(api.sites.link(id));
    panel.append(row);
  }
  for (const [name,ids] of declared) group('Review group · '+name,ids);
  for (const network of networks) group('PROPKA coupling',network);
  if (other.length) {
    panel.append(el('p','The state editor cannot change the following group members. Review the chemistry separately. Record a reason only if the existing state is appropriate.'));
    for (const id of other) {
      const input=ui.input('text','Reason to retain current chemistry');
      input.value=config().coupled_site_reviews?.[id] ?? '';
      input.onchange=()=>{
        const coupled_site_reviews={...config().coupled_site_reviews};
        if (input.value.trim()) coupled_site_reviews[id]=input.value.trim();
        else delete coupled_site_reviews[id];
        update({coupled_site_reviews});
        recount();
      };
      const values=(bySite.get(id) || []).map(p=>p.label+' '+p.pka.toFixed(2));
      api.sites.controls.set(id,input);
      panel.append(ui.field(id+' · '+values.join(', '),input));
    }
  }
  const list = table(['Residue','Current evidence','pKa','PROPKA burial','Groups','Explicit assignment','Acid oxygen']);
  for (const [id,row] of rows) {
    const groups = bySite.get(id) || [];
    const choices = row.evidence.disulfide ? ['CYX'] : states[row.parent].filter(s => s!=='CYX');
    const acid = row.parent==='ASP' || row.parent==='GLU';
    const active = row.parent==='ASP' ? 'ASH' : 'GLH';
    const prefix = row.parent==='ASP' ? 'OD' : 'OE';
    const oxygen = acid && !row.observed_protons?.length ? options(ui,'Protonated oxygen for '+id,[
      {value:'',label:'Template · '+prefix+'2'},prefix+'1',prefix+'2'
    ],config().acid_proton_sites?.[id],value=>{
      const acid_proton_sites={...config().acid_proton_sites};
      if (value) acid_proton_sites[id]=value;
      else delete acid_proton_sites[id];
      update({acid_proton_sites});
    }) : null;
    if (oxygen) oxygen.disabled=config().residue_states?.[id]!==active;
    const control = options(ui, 'State for '+id,[{value:'',label:needsReview([id,row]) ? 'Needs review' : 'Preserve '+row.state},
      ...choices.map(value=>({value,label:describe[value] || value}))],config().residue_states?.[id],value=>{
        const residue_states = {...config().residue_states};
        if (value) residue_states[id]=value;
        else delete residue_states[id];
        const acid_proton_sites={...config().acid_proton_sites};
        if (oxygen) {
          oxygen.disabled=value!==active;
          if (oxygen.disabled) {
            delete acid_proton_sites[id];
            oxygen.value='';
          }
        }
        update({residue_states,acid_proton_sites});
        recount();
      });
    const evidence = [
      ...Object.entries(row.evidence).map(([k,v])=>k.replaceAll('_',' ')+' '+v),
      ...(row.observed_protons || []).map(a=>a.name+' on '+a.parent_name),
      ...(row.metal_contacts || []).map(c=>c.name+' to '+c.metal+' '+c.metal_residue+' '+c.distance_angstrom.toFixed(2)+' Å'),
      ...(row.review_reasons || []).map(reason=>reason.replaceAll('_',' '))
    ];
    api.sites.controls.set(id,control);
    list.row(api.sites.link(id,row.parent+' '+id),evidence.join(' · ') || 'Needs a decision',
      groups.map(g=>g.group+' '+Number(g.pka).toFixed(2)).join(', ') || '—',
      groups.filter(g=>Number.isFinite(g.burial)).map(g=>g.group+' '+g.burial.toFixed(2)).join(', ') || '—',
      [...declared.filter(([,ids])=>ids.includes(id)).map(([name])=>name),
        ...groups.flatMap(g=>g.coupled)].join(', ') || '—',control,oxygen || (acid ? row.proton_sites.join(', ') : '—'));
  }
  panel.append(list.wrap);
}

function revisionPanel(root, data, tool, api) {
  const warning=el('p');
  warning.setAttribute('role','status');
  const panel=el('div',null,'cs-grid');
  root.append(warning,panel);
  const inputs=data.kind==='hydroxyl' ? data.report.inputs : {bundle:data.bundle};
  const revise=()=>{
    const draft=api.config();
    let issue='';
    if (data.package_sha256!==draft.expected_sha256 ||
        Object.entries(inputs).some(([key,value])=>draft[key]!==value)) {
      issue='The reviewed input changed. Restore the original fields or start from a matching result.';
    } else if (data.kind==='prepared' && tool==='derive') {
      if (draft.purpose && !['canonical','refinement',draft.purpose].includes(data.purpose)) {
        issue='The parent is a '+data.purpose+' derivative. Start from the canonical revision to change methods.';
      } else if (Boolean(draft.exposure)!==data.exposure) {
        issue='Water exposure settings changed. Restore the setting or run a derivative without edits to refresh the evidence.';
      }
    }
    panel.hidden=Boolean(issue);
    warning.textContent=issue;
  };
  api.refreshRevision=revise;
  revise();
  if (tool==='derive' && data.kind==='prepared' && data.water_rule_version!==data.report.waters.rules.version) {
    panel.append(el('p','The parent uses earlier water rules. Run a derivative without edits to refresh the evidence before removing sites.'));
  }
  return panel;
}

export function mount(host, initial) {
  let context = initial;
  const root = el('div', null, 'cs-workbench');
  const style = el('link');
  style.rel = 'stylesheet';
  style.href = new URL('./workbench.css',import.meta.url).href;
  host.append(style,root);
  const fields=[];
  let disposed=false;
  const tool=context.toolId.split('/')[1];
  const source=context.config.__gui_source_job_ids?.at(-1);
  const ui=context.ui;
  let current={...initial.config};
  function update(patch) {
    if (disposed) return;
    current={...current,...patch};
    api.sites?.invalidate();
    api.refreshChemistry?.();
    api.refreshRevision?.();
    api.refreshModelling?.();
    context.onChange(patch);
    for (const field of fields) field.update();
  }
  function environmentFrame(data,title) {
    const preview=environmentPreview(data,title);
    if (context.createStructureViewer) return context.createStructureViewer(preview);
    // Compatibility with 0.12 hosts that only expose the original Mol* panel.
    const frame=el('iframe');
    frame.title=title;
    frame.src=new URL('./environment.html',import.meta.url).href;
    frame.onload=()=>frame.contentWindow?.postMessage({type:'caddforge-environment',preview},window.location.origin);
    return frame;
  }
  const api={el,button,options,table,ui,config:()=>current,update,context:()=>context,source,environmentFrame};
  function native(name,parent=root) {
    const target=el('div');
    parent.append(target);
    fields.push(context.mountField(target,[name]));
  }
  function fallback() {
    const names={inspect:['selection','review_groups'],prepare:['selection','review_groups','residue_states','acid_proton_sites','coupled_site_reviews','water_decisions'],derive:['water_decisions','hydroxyl_edits'],microstates:['hypotheses']};
    if (tool==='model') return modellingEditor(root,null,api,native);
    for (const name of names[tool] || []) native(name);
  }
  function render(data) {
    root.replaceChildren();
    if (tool==='inspect' && data?.kind==='download') {
      root.append(el('p','Inspect the downloaded structure first. Then choose Revise selection in Results to review chains, ligands and alternate conformations in the viewer.'));
      fallback();
      return;
    }
    if (!data) {
      root.append(el('p','For guided review, start from an inspection or preparation result. Direct configuration is available here.'));
      fallback();
      return;
    }
    const report=data.report;
    if (!report || (['derive','microstates'].includes(tool) && data.package_sha256!==current.expected_sha256) ||
        (tool==='microstates' && !report.states) ||
        (tool==='prepare' && data.inspection_path!==current.inspection_path) ||
        (['inspect','model'].includes(tool) && data.kind!=='inspection') ||
        (report.source_sha256 && report.source_sha256!==current.expected_sha256)) {
      root.append(el('p','The source is different from the reviewed result. Open a matching result or check the direct configuration.'));
      fallback();
      return;
    }
    if (tool==='derive' && data.kind==='hydroxyl') {
      if (Object.entries(report.inputs).some(([key,value])=>current[key]!==value)) {
        root.append(el('p','The evidence changed. Open the verified analysis again to select rotations.'));
        fallback();
      } else hydroxylEditor(revisionPanel(root,data,tool,api),report,api);
      return;
    }
    if (report.selected) {
      root.append(el('h3',(report.entry || 'Local structure')+' · '+report.selected.residues+' residues'),
        el('p','Model '+report.selected.model_number+' · '+report.selected.assembly+' · '+report.selected.atoms+' atoms'));
      if (report.model_confidence) {
        const metric=report.model_confidence;
        const title=[metric.database,metric.model_entity,
          metric.model_version ? 'version '+metric.model_version : '',
          metric.global_plddt!=null ? 'source pLDDT '+metric.global_plddt.toFixed(2) : '',
          metric.pae ? 'PAE '+metric.pae.size+' × '+metric.pae.size : ''].filter(Boolean);
        root.append(el('p',title.join(' · ')),el('p',metric.scope));
        if (metric.confidence_review) {
          const review=metric.confidence_review;
          root.append(el('p','Reviewed pLDDT discrepancy · API '+review.api_plddt+
            ' · coordinate file '+review.model_plddt+'. Both values are preserved.'));
        }
      }
      const evidence=report.experimental_evidence;
      if (evidence?.metadata?.title) root.append(el('p',evidence.metadata.title));
      const measurements=[report.method, report.resolution_angstrom ? report.resolution_angstrom+' Å' : '',
        evidence?.validation ? evidence.validation.matched_instances+' wwPDB validation matches' : '',
        evidence?.sifts?.level==='residue' ? evidence.sifts.matched_instances+' UniProt matches' : '',
        evidence?.sifts?.level==='segment' ? 'UniProt segments only' : ''].filter(Boolean);
      if (measurements.length) root.append(el('p',measurements.join(' · ')));
      api.sites=siteInspector(report,api,data);
      api.sites.lookup(root);
      if (tool==='model') {
        modellingEditor(root,report,api,native);
        return;
      }
      api.refreshChemistry=chemistryReview(root,report,api);
      if (report.issues.length) findings(root,report,api);
    }
    if (tool==='inspect') {
      selection(root,report,api);
      return;
    }
    if (tool==='prepare') {
      root.append(el('p','The inspected selection is fixed. To change assemblies, components or alternative sites, use Revise selection on the inspection result.'));
      api.decisions=el('div',null,'cs-grid');
      root.append(api.decisions);
      protonation(api.decisions,report,api);
      waterEditor(api.decisions,report.waters,api);
      api.refreshChemistry?.();
    }
    if (tool==='microstates') hypothesesEditor(revisionPanel(root,data,tool,api),report,api,states,describe);
    if (tool==='derive') waterEditor(revisionPanel(root,data,tool,api),report.waters,api);
  }
  async function load() {
    if (tool==='fetch') { downloadEditor(root,api); return; }
    if (!source) { render(null); return; }
    context.setBusy(true);
    root.append(el('p','Loading verified observations…'));
    try {
      const data=await context.apiGet('/api/v1/ext/structure/review/'+encodeURIComponent(source),{signal:context.signal});
      if (!disposed) render(data);
    } catch (error) {
      if (disposed || context.signal.aborted) return;
      render(null);
      root.prepend(el('p','Guided review unavailable. '+error.message));
    } finally { context.setBusy(false); }
  }
  void load();
  return {
    update(next) {
      context=next;
      current={...next.config};
      api.sites?.invalidate();
      api.refreshWaters?.();
      api.refreshSearch?.();
      api.refreshModelling?.();
      api.refreshChemistry?.();
      api.refreshRevision?.();
      for (const field of fields) field.update();
    },
    dispose() {
      disposed=true;
      api.sites?.close();
      for (const field of fields) field.dispose();
      style.remove();
      root.remove();
    }
  };
}
