/** Choose coordinates from a committed, paginated Workbench analysis. */
export function entryDraft(data, row) {
  const local = data.provider === 'local';
  if (!/^(?:[1-9][a-z0-9]{3}|pdb_[a-z0-9]{8})$/.test(row.pdb_id) ||
      (!local && data.provider !== 'rcsb')) {
    throw new Error('Unexpected search entry or source.');
  }
  const valid = value => typeof value === 'string' && /^[a-f0-9]{64}$/.test(value);
  if (local && (!data.database_dir || !valid(data.snapshot) || !valid(row.sha256))) {
    throw new Error('Missing coordinate revision for this local search.');
  }
  return {
    identifier:row.pdb_id, resource:'coordinates', provider:'rcsb', assembly_id:null,
    prediction_id:null, include_pae:false, confidence_review:null, refresh:false,
    input_path:null, assembly_parent_path:null, mirror_dir:null,
    database_dir:local ? data.database_dir : null,
    snapshot:local ? data.snapshot : null,
    expected_sha256:local ? row.sha256 : null, offline:local
  };
}

export function entryColumns(data) {
  const columns = [['Entry', row=>row.pdb_id.toUpperCase()]];
  if (!data.legacy_scores_only) {
    columns.push(
      ['Title', row=>row.title || '—'],
      ['Method', row=>row.method || '—'],
      ['Resolution (Å)', row=>row.resolution_A ?? '—'],
      ['Ligands', row=>row.ligands || '—']
    );
    if (data.provider==='rcsb') columns.push(['Polymer chains', row=>row.chains || '—']);
  }
  if (data.provider==='rcsb') columns.push(['RCSB score', row=>Number.isFinite(row.score)
    ? Number(row.score.toPrecision(6)) : '—']);
  if (data.sequence_engine) {
    const percent=value=>(100*value).toFixed(1)+'%';
    columns.push(['Best chain · identity / coverage', row=>row.best_chain
      ? row.best_chain+' · '+percent(row.identity)+' / '+percent(row.query_coverage) : '—']);
  }
  return columns;
}

export function pdbIds(value) {
  const tokens=(value || '').trim().toLowerCase().split(/[,\s]+/).filter(Boolean);
  return [...new Set(tokens.map(code=>code.replace(/^pdb_0000([1-9][a-z0-9]{3})$/, '$1')))];
}

export function searchResults(panel, data, api) {
  const {el,button,table,ui,update,source} = api;
  const selected = new Set(pdbIds(api.config().identifier));
  const clear = button('Clear selection',()=>{selected.clear(); commit();});
  function commit() {
    update({identifier: [...selected].join(', ') || null, expected_sha256:null});
    refresh();
  }
  function refresh() {
    const n=selected.size;
    selection.textContent=n ? n+' selected · '+[...selected].join(', ').toUpperCase()
      : 'Select one or more PDB entries to download.';
    clear.disabled=!n;
    for (const input of target.querySelectorAll('input[type=checkbox]')) input.checked=selected.has(input.value);
  }
  const count = el('span');
  const selection = el('p');
  count.setAttribute('role','status');
  selection.setAttribute('role','status');
  const target = el('div');
  const columns = entryColumns(data);
  const filter = ui.input('search',data.legacy_scores_only ? 'Entry ID' : 'ID, title, ligand or method');
  const limit = 25;
  let offset = 0;
  let query = '';
  let generation = 0;
  const next = button('Next',()=>load(offset+limit));
  const previous = button('Previous',()=>load(offset-limit));
  const apply = () => { query=filter.value.trim(); void load(0); };
  filter.onkeydown = event => {
    if (event.key === 'Enter') { event.preventDefault(); apply(); }
  };
  const navigation = el('div',null,'cs-inline');
  navigation.append(ui.field('Filter returned entries',filter),button('Filter',apply),previous,next,count);
  const notice = el('p');
  notice.hidden = true;
  filter.setAttribute('aria-label','Filter returned entries');
  const selectedRow=el('div',null,'cs-inline');
  selectedRow.append(selection, clear);
  panel.append(notice, navigation, selectedRow, target);
  refresh();

  async function load(start) {
    const request=++generation;
    const {apiGet,signal}=api.context();
    const params=new URLSearchParams({view_id:'entries', offset:String(start), limit:String(limit), search:query});
    previous.disabled=next.disabled=true;
    count.textContent='Loading entries…';
    target.replaceChildren();
    try {
      const page = await apiGet('/api/v1/jobs/'+encodeURIComponent(source)+'/analysis?'+params,{signal});
      if (signal.aborted || request!==generation) return;
      if (page.view_id!=='entries' || page.offset!==start || page.total>data.returned ||
          (!query && page.total!==data.returned) || page.items.length>limit) {
        throw new Error('The result page does not match the recorded search.');
      }
      notice.textContent = (page.warnings || []).join(' ');
      if (data.legacy_scores_only) {
        notice.textContent = 'This earlier search saved only IDs and scores. Run PDB Search again for entry details.';
      }
      notice.hidden = !notice.textContent;
      const list = table(['Select',...columns.map(([label])=>label)]);
      for (const row of page.items) {
        const {identifier} = entryDraft(data,row);
        const check=ui.checkbox(selected.has(identifier));
        check.value=identifier;
        check.setAttribute('aria-label','Select '+identifier.toUpperCase());
        check.onchange=()=>{
          if (check.checked) selected.add(identifier);
          else selected.delete(identifier);
          commit();
        };
        list.row(check,...columns.map(([,value])=>value(row)));
      }
      offset=start;
      const end=start+page.items.length;
      count.textContent=page.total ? (start+1)+'–'+end+' of '+page.total : 'No matching entries';
      previous.disabled=start===0;
      next.disabled=end>=page.total;
      if (page.total) target.append(list.wrap);
    } catch (err) {
      if (!signal.aborted && request===generation) count.textContent='Could not load entries. '+err.message;
    }
  }
  void load(0);
}
