/** Labels and coordinates for the Workbench viewer, from one verified review response. */
export function environmentPreview(data, title) {
  if (data.site) {
    return {
      title,
      description: 'Compare the recorded and proposed hydrogen positions in the same 4 Å environment.',
      structures: [
        {label: 'Reviewed parent', mmcif: data.before},
        {label: 'Proposed rotation', mmcif: data.after},
      ],
      showHydrogens: true,
    };
  }
  if (data.focus_id) {
    const structures = [
      {label: 'Inspected environment', mmcif: data.mmcif},
      {label: data.name + ' ' + data.residue, mmcif: data.focus},
    ];
    if (data.atom) structures.push({label: 'Atom ' + data.focus_id, mmcif: data.atom});
    return {
      title,
      description: 'Switch between the inspected site and its surroundings. Draft changes are excluded.',
      structures,
    };
  }
  const structures = [{
    label: data.historical ? 'Archived site with remaining partners' : 'Contact environment',
    mmcif: data.mmcif,
  }];
  if (data.focus) structures.push({label: 'Water ' + data.water_id, mmcif: data.focus});
  return {
    title,
    description: data.historical
      ? 'Archived position with surviving partners at their current coordinates. No changes are applied.'
      : 'Recorded contact partners in the selected coordinate frame.',
    structures,
  };
}
