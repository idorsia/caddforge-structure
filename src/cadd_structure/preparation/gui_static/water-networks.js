/** Preview only deletions from the worker's recorded, undirected candidate graph. */
export function waterNetworks(rows) {
  const sites=new Map(rows.map(row=>[row.id,row]));
  const groups=new Map();
  for (const row of rows) {
    if (!row.network_id) continue;
    const id=row.network_id;
    if (!groups.has(id)) groups.set(id,{id,edges:new Map(),partners:new Map(),complete:true});
    const group=groups.get(id);
    const adjacent=new Set(), partners=new Set();
    for (const contact of row.contacts) {
      if (contact.kind!=='polar_candidate') continue;
      const site=sites.get(contact.residue);
      if (!site) {
        partners.add([contact.partner_kind,contact.residue].filter(Boolean).join(' '));
      } else if (site.network_id===id && site.id!==row.id) {
        adjacent.add(site.id);
      } else {
        group.complete=false;
      }
    }
    group.edges.set(row.id,adjacent);
    group.partners.set(row.id,partners);
  }
  for (const group of groups.values()) {
    for (const [site,adjacent] of group.edges) {
      if (sites.get(site).network_size!==group.edges.size || !adjacent.size ||
          [...adjacent].some(id=>!group.edges.get(id)?.has(site))) group.complete=false;
    }
  }
  return groups;
}

export function withoutWaters(group,removals) {
  if (!group.complete) return null;
  const removed=[], retained=new Set(), lost=new Set();
  let lostEdges=0;
  for (const [id,adjacent] of group.edges) {
    if (removals.has(id)) {
      removed.push(id);
      for (const partner of group.partners.get(id)) lost.add(partner);
      for (const other of adjacent) {
        if (!removals.has(other) || id<other) lostEdges++;
      }
    } else retained.add(id);
  }
  const fragments=[];
  for (const seed of retained) {
    const members=[], queue=[seed], partners=new Set();
    retained.delete(seed);
    while (queue.length) {
      const id=queue.pop();
      members.push(id);
      for (const partner of group.partners.get(id)) {
        partners.add(partner);
        lost.delete(partner);
      }
      for (const other of group.edges.get(id)) {
        if (retained.delete(other)) queue.push(other);
      }
    }
    fragments.push({members:members.sort(),partners:[...partners].sort()});
  }
  return {removed:removed.sort(),lostEdges,lost:[...lost].sort(),fragments};
}

export function networkPreview(groups,proposed,previous,api) {
  const {el,table}=api;
  const removals=new Set(proposed);
  for (const row of previous.values()) if (row.action==='remove') removals.add(row.water_id);
  const affected=[];
  for (const group of groups.values()) {
    if ([...group.edges.keys()].some(id=>removals.has(id))) affected.push(group);
  }
  if (!affected.length) return el('p','No recorded water network is affected.');
  const block=el('div',null,'cs-grid');
  block.append(el('h4','Water networks after proposed removals'),
    el('p','Includes draft removals. Each group uses only surviving oxygen contacts. Restored sites and new contacts are evaluated on submission. Polar partners listed as lost have no surviving contact in that network.'));
  const list=table(['Network','Removed','Lost water pairs','Remaining groups','Lost polar partners']);
  for (const group of affected) {
    const change=withoutWaters(group,removals);
    if (!change) {
      list.row(group.id,'—','—','Incomplete contact record','—');
      continue;
    }
    const count=change.fragments.length;
    const detail=el('details');
    detail.append(el('summary',count===0 ? 'None left' : count===1 ? 'One group' : 'Split into '+count+' groups'));
    for (const fragment of change.fragments) {
      detail.append(el('p',fragment.members.join(', ')),
        el('p','Polar partners · '+(fragment.partners.join(', ') || 'None')));
    }
    list.row(group.id,change.removed.join(', '),change.lostEdges,detail,change.lost.join(', ') || 'None');
  }
  block.append(list.wrap);
  return block;
}
