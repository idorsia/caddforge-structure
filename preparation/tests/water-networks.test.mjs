import { test } from 'node:test';
import assert from 'node:assert/strict';
import { waterNetworks, withoutWaters } from '../../src/cadd_structure/preparation/gui_static/water-networks.js';
import { bulkWaterCandidates, waterDecisionSummary } from '../../src/cadd_structure/preparation/gui_static/waters.js';

function fixture(cycle=false) {
  const rows=['A','B','C','D'].map(id=>({id,network_id:'A',network_size:4,contacts:[]}));
  const [a,b,c,d]=rows;
  const pairs=[[a,b],[b,c],[c,d]];
  if (cycle) pairs.push([d,a]);
  for (const [left,right] of pairs) {
    left.contacts.push({kind:'polar_candidate',residue:right.id,partner_kind:'water'});
    right.contacts.push({kind:'polar_candidate',residue:left.id,partner_kind:'water'});
  }
  a.contacts.push({kind:'polar_candidate',residue:'A:33',partner_kind:'protein'});
  b.contacts.push({kind:'polar_candidate',residue:'A:33',partner_kind:'protein'});
  b.contacts.push({kind:'polar_candidate',residue:'B:1',partner_kind:'ligand'});
  b.contacts.push({kind:'polar_candidate',residue:'B:1',partner_kind:'ligand'});
  b.contacts.push({kind:'unresolved_polar_neighbor',residue:'Z:310',partner_kind:'protein'});
  c.contacts.push({kind:'coordination_candidate',residue:'M:1',partner_kind:'ion'});
  c.protected=true;
  return rows;
}

test('water review separates the source inventory from pending decisions',()=>{
  const rows=fixture(), before=JSON.stringify(rows);
  const choices=new Map([['A',{action:'protect'}],['B',{action:'retain'}],
    ['D',{action:'remove'}],['archived',{action:'restore'}]]);
  assert.equal(waterDecisionSummary(rows,choices),
    '4 retained in source (1 protected) · Draft decisions · 1 to retain · 1 to protect · 1 removal · 1 restoration');
  choices.clear();
  assert.equal(waterDecisionSummary(rows,choices),
    '4 retained in source (1 protected) · Draft decisions · 0 to retain · 0 to protect · 0 removals · 0 restorations');
  assert.equal(JSON.stringify(rows),before);
});

test('bulk edits respect source protection, retained sites and previous draft decisions',()=>{
  const rows=fixture();
  rows[0].manually_retained=true;
  const choices=new Map([['B',{action:'protect'}]]);
  const eligible=()=>bulkWaterCandidates(rows,choices).map(w=>w.id);
  assert.deepEqual(eligible(),['D']);
  choices.set('D',{action:'retain'});
  assert.deepEqual(eligible(),[]);
  choices.delete('B');
  assert.deepEqual(eligible(),['B']);
});

test('removing a bridge distinguishes unique and shared polar partners',()=>{
  const rows=fixture();
  const before=JSON.stringify(rows);
  const graph=waterNetworks(rows).get('A');
  assert.deepEqual(withoutWaters(graph,new Set(['B'])),{
    removed:['B'],lostEdges:2,lost:['ligand B:1'],
    fragments:[{members:['A'],partners:['protein A:33']},{members:['C','D'],partners:[]}]
  });
  assert.equal(JSON.stringify(rows),before);
  assert.equal(withoutWaters(graph,new Set()).fragments.length,1);
});

test('consider all requested deletions and count shared edges once',()=>{
  const graph=waterNetworks(fixture(true)).get('A');
  assert.equal(withoutWaters(graph,new Set(['B'])).fragments.length,1);
  assert.equal(withoutWaters(graph,new Set(['B','D'])).fragments.length,2);
  const change=withoutWaters(graph,new Set(['A','B','elsewhere']));
  assert.equal(change.lostEdges,3);
  assert.deepEqual(change.lost,['ligand B:1','protein A:33']);
  assert.deepEqual(change.fragments,[{members:['C','D'],partners:[]}]);
  assert.deepEqual(withoutWaters(graph,new Set(['A','B','C','D'])).fragments,[]);
});

test('withhold predictions for inconsistent or partial graph records',()=>{
  for (const damage of [rows=>rows.pop(),rows=>rows[0].contacts.shift(), rows=>rows[3].network_size=6]) {
    const rows=fixture();
    damage(rows);
    assert.equal(withoutWaters(waterNetworks(rows).get('A'),new Set(['C'])),null);
  }
});
