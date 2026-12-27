/** Public archive selection inside Workbench. Local inputs belong to downstream tools. */
import { pdbIds, searchResults } from './search.js';

const sources = [['pdb','PDB IDs'], ['search','Previous job'], ['alphafold','AlphaFold DB']];

export function sourcePatch(mode, jobId=null) {
  // Clear incompatible revisions and identifiers together. Preserve compute settings.
  return {
    identifier:null, resource:'coordinates', provider:mode==='alphafold' ? 'alphafold' : 'rcsb',
    assembly_id:null, prediction_id:null, include_pae:false, confidence_review:null,
    expected_sha256:null, input_path:null, assembly_parent_path:null, database_dir:null,
    mirror_dir:null, shared_cache_dir:null, cache_dir:null, snapshot:null, offline:false, refresh:false,
    __gui_source_job_ids:jobId ? [jobId] : [],
  };
}

function field(ui,label,control) {
  control.setAttribute('aria-label',label);
  return ui.field(label,control);
}

export function downloadEditor(root,api) {
  const {el,button,ui,config,update}=api;
  const original=config();
  const source=original.__gui_source_job_ids?.at(-1);
  let mode=source ? 'search' : original.provider==='alphafold' ? 'alphafold' : 'pdb';
  const tabs=el('div',null,'input-tabs');
  tabs.setAttribute('role','group');
  tabs.setAttribute('aria-label','Download source');
  const content=el('div',null,'cs-grid');
  root.classList.add('cs-download');
  function switchTo(next) {
    if (mode===next) return;
    mode=next;
    update(sourcePatch(mode));
    render();
  }
  const buttons=sources.map(([key,label])=>{
    const tab=button(label,()=>switchTo(key));
    tabs.append(tab);
    return tab;
  });
  function render() {
    root.replaceChildren(tabs,content);
    content.replaceChildren();
    buttons.forEach((tab,i)=>{
      const selected=sources[i][0]===mode;
      tab.className=selected ? 'active' : '';
      tab.setAttribute('aria-pressed',String(selected));
    });
    if (mode==='alphafold') {
      const id=ui.input('text','P69905');
      id.value=config().identifier || '';
      const model=ui.input('text','AF-P69905-F1');
      model.value=config().prediction_id || '';
      const pae=ui.checkbox(Boolean(config().include_pae));
      id.oninput=()=>{
        model.value='';
        update({identifier:id.value.trim() || null, prediction_id:null, expected_sha256:null, confidence_review:null});
      };
      model.oninput=()=>update({prediction_id:model.value.trim() || null, expected_sha256:null, confidence_review:null});
      pae.onchange=()=>update({include_pae:pae.checked});
      const include=el('label',null,'cs-inline');
      include.append(pae,'Include predicted aligned error (PAE)');
      const advanced=el('details');
      advanced.open=Boolean(model.value);
      advanced.append(el('summary','Select a specific model (optional)'),
        field(ui,'AlphaFold model ID',model),
        el('p','Specify a model if the accession has more than one prediction.'));
      content.append(field(ui,'UniProt ID',id),
        el('p','Enter one UniProt accession to download a predicted monomer and its confidence metadata.'),
        include,advanced);
      return;
    }
    const archive=ui.select([{value:'rcsb',label:'RCSB PDB'},{value:'pdbe',label:'PDBe'}]);
    archive.value=config().provider || 'rcsb';
    archive.onchange=()=>update({provider:archive.value, expected_sha256:null});
    const controls=[field(ui,'Download from',archive)];
    const entries=el('div',null,'cs-grid');
    if (mode==='pdb') {
      const ids=ui.textarea('4s0v, 6tp3, 6tot');
      ids.rows=2;
      ids.value=config().identifier || '';
      ids.spellcheck=false;
      const hint=el('p');
      hint.setAttribute('role','status');
      const target=ui.select([{value:'coordinates',label:'Deposited coordinates'},
        {value:'assembly',label:'Biological assembly'}]);
      target.value=config().resource || 'coordinates';
      const assembly=ui.numberInput(config().assembly_id ?? 1);
      assembly.min='1';
      assembly.step='1';
      const number=field(ui,'Assembly number',assembly);
      function describe() {
        const unique=pdbIds(ids.value);
        const invalid=unique.filter(code=>!/^(?:[1-9][a-z0-9]{3}|pdb_[a-z0-9]{8})$/.test(code));
        number.hidden=target.value!=='assembly';
        number.style.display=number.hidden ? 'none' : 'grid';
        hint.textContent=invalid.length ? 'Check PDB IDs · '+invalid.join(', ') :
          !number.hidden && unique.length>1 ? 'Use one PDB ID for a biological assembly.' :
          unique.length ? unique.length+' unique '+(unique.length===1?'entry':'entries')+' · '+unique.join(', ').toUpperCase() :
          'Separate IDs with commas, spaces or line breaks.';
      }
      ids.oninput=()=>{update({identifier:ids.value || null,expected_sha256:null});describe();};
      target.onchange=assembly.oninput=()=>{
        update({resource:target.value, assembly_id:target.value==='assembly' ? Number(assembly.value) : null,
          expected_sha256:null});
        describe();
      };
      describe();
      content.append(field(ui,'PDB IDs',ids),hint);
      controls.push(field(ui,'Structure',target),number);
    } else {
      previousSearch(content,entries,api,controls);
    }
    content.append(ui.row(controls,170),entries);
  }
  if (original.input_path || original.assembly_parent_path || original.database_dir || original.offline ||
      original.snapshot || original.mirror_dir || original.shared_cache_dir || original.cache_dir ||
      (original.resource && !['coordinates','assembly'].includes(original.resource))) {
    // A legacy draft may include private data. Require an explicit reset before a public request.
    root.append(el('p','This saved configuration uses a different source. Open local files in Inspect Structure.'),
      button('Start a new download',()=>{mode=''; switchTo('pdb');}));
  } else render();
}

function previousSearch(panel,entries,api,controls) {
  const {el,ui,button,config,context,update}=api;
  const {apiGet,signal}=context();
  const picker=ui.select();
  const status=el('p');
  status.setAttribute('role','status');
  const more=button('More searches',()=>load(nextOffset));
  more.hidden=true;
  const options=new Map();
  let selected=config().__gui_source_job_ids?.at(-1) || '';
  let nextOffset=null;
  let generation=0;
  controls.unshift(field(ui,'PDB Search results',picker));
  panel.append(status,more);
  async function choose(id) {
    const request=++generation;
    entries.replaceChildren();
    if (id!==selected) {
      update({...sourcePatch('search',id),provider:config().provider});
      selected=id;
    }
    status.textContent='';
    if (!id) return;
    status.textContent='Reading the selected search…';
    try {
      const data=await apiGet('/api/v1/ext/structure/review/'+encodeURIComponent(id),{signal});
      if (signal.aborted || request!==generation || !picker.isConnected) return;
      if (data.kind!=='search' || data.provider!=='rcsb') throw new Error('Choose a public PDB search.');
      status.textContent='';
      searchResults(entries,data,{...api,source:id});
    } catch (err) {
      if (!signal.aborted && request===generation) status.textContent='Cannot open this search. '+err.message;
    }
  }
  async function load(offset) {
    picker.disabled=more.disabled=true;
    status.textContent='Loading PDB searches…';
    const params=new URLSearchParams({offset:String(offset)});
    if (selected) params.set('selected',selected);
    try {
      const page=await apiGet('/api/v1/ext/structure/pdb-searches?'+params,{signal});
      if (signal.aborted || !picker.isConnected) return;
      for (const row of page.items) options.set(row.job_id,row);
      picker.replaceChildren(new Option('Select a completed PDB search',''));
      for (const row of options.values()) {
        const label=row.job_name+' · '+row.returned+' '+(row.returned===1?'entry':'entries')+' · '+row.job_id.slice(0,8);
        picker.add(new Option(label,row.job_id));
      }
      nextOffset=page.next_offset;
      more.hidden=nextOffset==null;
      picker.value=selected;
      status.textContent=options.size ? '' : 'No completed public PDB searches with results found.';
      if (selected && !options.has(selected)) status.textContent='The previous search is unavailable. Select another search.';
      else if (!offset && selected) void choose(selected);
    } catch (err) {
      if (!signal.aborted) status.textContent='Cannot load PDB searches. '+err.message;
    } finally { picker.disabled=more.disabled=false; }
  }
  picker.onchange=()=>void choose(picker.value);
  void load(0);
}
