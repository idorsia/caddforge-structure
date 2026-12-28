// Use the Workbench's own Mol* panel and bundled assets. The frame bounds
// its global keyboard listeners and WebGL lifetime to this one open preview.
window.__BASE_PATH__=new URL('../../../',import.meta.url).pathname.replace(/\/$/,'');
window.addEventListener('message',async event=>{
  if (event.origin!==window.location.origin || event.source!==window.parent || event.data?.type!=='caddforge-environment') return;
  const {title,description,structures}=event.data.preview;
  const files=structures.map(({mmcif,label})=>({
    url:URL.createObjectURL(new Blob([mmcif],{type:'chemical/x-mmcif'})),format:'mmcif',
    name:label
  }));
  const release=()=>files.forEach(file=>URL.revokeObjectURL(file.url));
  try {
    const {createDockingMolstarViewer}=await import('../../assets/molstar_viewer.js');
    const viewer=createDockingMolstarViewer({
      title,description,
      showReceptorControl:false,showPoseSelect:files.length>1,showSequenceButtons:false,enableKeyboardSequence:false});
    document.body.replaceChildren(viewer.panel);
    window.addEventListener('pagehide',release,{once:true});
    await viewer.setDataset(files.length>1 ? {poseFiles:files} : {receptorFile:files[0]});
  } catch (error) {
    release();
    document.body.textContent='Unable to show this site in the shared viewer. '+error.message;
  }
},{once:true});
