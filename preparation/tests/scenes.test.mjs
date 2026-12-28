import { test } from 'node:test';
import assert from 'node:assert/strict';
import { environmentPreview } from '../../src/cadd_structure/preparation/gui_static/scenes.js';

test('site views use the inspection, residue and optional single atom in that order', () => {
  const site = {focus_id:'A:2', name:'HIS', residue:'A:2', mmcif:'data_shell', focus:'data_HIS'};
  const result = environmentPreview(site, 'Site A:2');
  assert.equal(result.title, 'Site A:2');
  assert.deepEqual(result.structures, [
    {label:'Inspected environment', mmcif:'data_shell'}, {label:'HIS A:2', mmcif:'data_HIS'},
  ]);
  const atom = environmentPreview({...site, focus_id:'A:2:ND1', atom:'data_ND1'}, 'ND1');
  assert.deepEqual(atom.structures.at(-1), {label:'Atom A:2:ND1', mmcif:'data_ND1'});
});

test('water views distinguish an archive from a retained site and omit absent focus coordinates', () => {
  const water = {water_id:'A:130', mmcif:'data_water'};
  assert.deepEqual(environmentPreview(water, 'Water').structures,
    [{label:'Contact environment', mmcif:'data_water'}]);
  const archived = environmentPreview({...water, historical:true, focus:'data_focus'}, 'Water');
  assert.match(archived.structures[0].label, /Archived/);
  assert.deepEqual(archived.structures[1], {label:'Water A:130', mmcif:'data_focus'});
  assert.match(archived.description, /No changes/);
});

test('hydroxyl alternatives start with hydrogens shown and label the proposal', () => {
  const preview = environmentPreview({site:'A:3:OH', before:'data_a', after:'data_b'}, 'OH');
  assert.equal(preview.showHydrogens, true);
  assert.deepEqual(preview.structures, [
    {label:'Reviewed parent', mmcif:'data_a'}, {label:'Proposed rotation', mmcif:'data_b'},
  ]);
});
