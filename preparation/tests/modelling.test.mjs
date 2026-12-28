import {test} from 'node:test';
import assert from 'node:assert/strict';
import { taskState } from '../../src/cadd_structure/preparation/gui_static/modelling.js';

const gap={chain:'B',loop:{left:'B:1',right:'B:4',sequence:'AG'}};
const missing={chain:'A',sidechains:['A:15','A:98']};

test('specific tasks require an explicit choice and never replace another study',()=>{
  assert.equal(taskState({chain:'A'},gap),'available');
  assert.equal(taskState(gap,gap),'selected');
  assert.equal(taskState({...gap,chain:'A'},gap),'occupied');
  assert.equal(taskState({...gap,loop:{...gap.loop,sequence:'GA'}},gap),'occupied');
  assert.equal(taskState(gap,missing),'occupied');
  assert.equal(taskState(missing,gap),'occupied');
  assert.equal(taskState({...missing,sidechains:['A:98','A:15']},missing),'selected');
  assert.equal(taskState({...missing,sidechains:['A:98']},missing),'occupied');
});

test('existing guides and homology alignments require review before replacing a study',()=>{
  assert.equal(taskState({homology:{target:'TT'},chain:'A'},missing),'occupied');
  for (const key of ['guide','guide_path','guide_record','guide_metadata_path','guide_pae_path']) {
    assert.equal(taskState({[key]:'existing'},gap),'occupied');
  }
});
