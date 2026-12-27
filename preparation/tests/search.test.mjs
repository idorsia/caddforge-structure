import { test } from 'node:test';
import assert from 'node:assert/strict';
import { entryColumns, entryDraft, pdbIds } from '../../src/cadd_structure/preparation/gui_static/search.js';
import { sourcePatch } from '../../src/cadd_structure/preparation/gui_static/download.js';

const data = {provider:'local',database_dir:'/shared/index',snapshot:'a'.repeat(64)};
const hit = {pdb_id:'1e10',sha256:'b'.repeat(64)};

test('PDB lists accept commas, spaces and newlines in first occurrence order', () => {
  const expected=['4s0v','6tp3','6tot'];
  assert.deepEqual(pdbIds('4s0v, 6tp3, 6tot'),expected);
  assert.deepEqual(pdbIds('4S0V 6tp3 6tot'),expected);
  assert.deepEqual(pdbIds(' 4S0V, 6tp3\n6tot pdb_00004s0v, '),expected);
  assert.deepEqual(pdbIds('1e10 pdb_1000xyzz'),['1e10','pdb_1000xyzz']);
  assert.deepEqual(pdbIds(null),[]);
});

test('switching download sources clears IDs, provenance and incompatible requests', () => {
  const fromSearch=sourcePatch('search','job-1');
  assert.deepEqual(fromSearch.__gui_source_job_ids,['job-1']);
  const af={...fromSearch,identifier:'4s0v',expected_sha256:'c'.repeat(64),...sourcePatch('alphafold')};
  assert.deepEqual(af.__gui_source_job_ids,[]);
  assert.equal(af.provider,'alphafold');
  assert.equal(af.expected_sha256,null);
  assert.equal(af.identifier,null);
  const direct={...af,identifier:'P69905',include_pae:true,prediction_id:'AF-P69905-F1',...sourcePatch('pdb')};
  assert.equal(direct.provider,'rcsb');
  assert.equal(direct.include_pae,false);
  assert.equal(direct.prediction_id,null);
  assert.equal(direct.identifier,null);
});

test('the RCSB picker displays entry details, retains zero scores and marks missing resolution', () => {
  const columns = entryColumns({provider:'rcsb'});
  const display = row=>Object.fromEntries(columns.map(([label,value])=>[label,value(row)]));
  assert.deepEqual(display({pdb_id:'21ci',title:'Orexin receptor',method:'X-RAY DIFFRACTION',
    resolution_A:3.29,ligands:'A1MCY, SO4',chains:'A',score:0}), {
    Entry:'21CI',Title:'Orexin receptor',Method:'X-RAY DIFFRACTION','Resolution (Å)':3.29,
    Ligands:'A1MCY, SO4','Polymer chains':'A','RCSB score':0
  });
  assert.equal(display({pdb_id:'1r02',method:'SOLUTION NMR',resolution_A:null})['Resolution (Å)'],'—');
});

test('older remote searches and local sequence searches keep their own columns', () => {
  const legacy = entryColumns({provider:'rcsb',legacy_scores_only:true});
  assert.deepEqual(legacy.map(([label])=>label),['Entry','RCSB score']);
  const local = entryColumns({...data,sequence_engine:'gemmi'});
  assert.equal(local.some(([label])=>label==='RCSB score'),false);
  assert.equal(local.at(-1)[1]({best_chain:'B',identity:0.86,query_coverage:1}),'B · 86.0% / 100.0%');
});

test('choose a coordinate revision and clear any unrelated prediction or assembly', () => {
  const draft = entryDraft(data, hit);
  assert.equal(draft.identifier,hit.pdb_id);
  assert.equal(draft.offline,true);
  assert.equal(draft.snapshot,data.snapshot);
  assert.equal(draft.expected_sha256,hit.sha256);
  assert.equal(draft.database_dir,data.database_dir);
  assert.equal(draft.resource,'coordinates');
  for (const key of ['input_path','assembly_parent_path','prediction_id','assembly_id','mirror_dir','confidence_review']) {
    assert.equal(draft[key],null);
  }
  assert.equal(draft.include_pae,false);
  assert.equal(draft.refresh,false);
});

test('refuse a local hit without the complete revision or valid entry ID', () => {
  for (const field of ['snapshot','database_dir']) assert.throws(()=>entryDraft({...data,[field]:null},hit));
  for (const sha256 of [null,'','wrong']) assert.throws(()=>entryDraft(data,{...hit,sha256}));
  assert.throws(()=>entryDraft(data,{...hit,pdb_id:'../1e10'}));
});

test('public hits never inherit a local pin or path', () => {
  const draft = entryDraft({...data,provider:'rcsb'}, {...hit,pdb_id:'pdb_1000xyzz',score:0.71});
  assert.equal(draft.offline,false);
  assert.equal(draft.database_dir,null);
  assert.equal(draft.snapshot,null);
  assert.equal(draft.expected_sha256,null);
  assert.equal(draft.provider,'rcsb');
});
