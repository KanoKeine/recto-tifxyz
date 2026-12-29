/* Optional summary plot. Run after panels.py. All source observations remain
   subject to the Vesuvius Challenge data terms in DATA.md. */
const fs=require('node:fs'),p=require('node:path');
const {createCanvas,loadImage}=require('@napi-rs/canvas');
const dir='run/panels',cases=JSON.parse(fs.readFileSync(p.join(dir,'index.json'),'utf8')).filter(q=>q.kind==='median');
const plot=createCanvas(1300,987),c=plot.getContext('2d');
const ink='#163c39', muted='#45625e',warn='#9f4218',green='#00665a';
function text(value,x,y,size=20,color=ink,strong=false,align='left'){
 c.fillStyle=color;c.font=(strong?'700 ':'500 ')+size+'px Arial, sans-serif';
 c.textAlign=align;c.fillText(value,x,y)
}
async function panel(q,col,type) {
 const file=p.join(dir,q.stem+'-'+type+'.png'),im=await loadImage(file);
 const x=25+210*col;
 c.drawImage(im,x,0,196,196);
 if(type==='xy'){
   c.save();c.beginPath();c.rect(x,0,196,196);c.clip();
   const s=196/161;
   for(const [key,color,width]of [['reference','#222e2c',6],['reference','#fffbee',4],['gap','#12d499',1.8]]){
     c.beginPath();
     for(const [a,b]of q.lines[key]){
       c.moveTo(x+s*a[0],s*a[1]);
       c.lineTo(x+s*b[0],s*b[1])
     }
     c.strokeStyle=color;c.lineWidth=width;c.stroke();
   }
   c.restore()
 }
 const score=q.info.methods[type==='cubic'?'cubic_4':type];
 const label=score?score.mean.toFixed(3)+' vx':type==='xy'?'Z = '+q.center[2]:type==='input'?q.info.area+' hidden':'Existing trace';
 text(label,x+98,221,20,type==='gap'?(q.flags.length?warn:green):muted,true,'center')
}
(async()=>{
 c.fillStyle='#f7f6ef';c.fillRect(0,0,1300,987);
 text('Three held-out scrolls',25,47,36,ink,true);text('RECTO   /   LOWER MEDIAN PER SCROLL',1270,43,18,muted,true,'right');
 ['Masked','Harmonic','Cubic RBF','Recto','Reference','XY section'].forEach((t,j)=>text(t,123+210*j,90,22,ink,true,'center'));
 for(const [j,q]of cases.entries()){
   c.save();c.translate(0,148+270*j);
   text(q.scroll,25,-14,21,ink,true);
   text(q.flags.length?'Withheld':'For CT review',207,-14,19,q.flags.length?warn:green,true);
   text('Trial '+q.info.trial+'   /   32 of 64 by increasing mean error',1270,-14,18,muted,false,'right');
   for(const [i,key]of ['input','harmonic','cubic','gap','reference','xy'].entries())await panel(q,i,key);
   c.restore()
 }
 text('Mean XYZ error per gap in voxels. Green contours trace the fit over a white reference in the XY plane.',25,944,19);
 text('Vesuvius Challenge CT Scans of Herculaneum Papyri · Angelotti et al. · cropped and resampled · CC BY-NC 4.0',25,973,17,muted);
 fs.writeFileSync('reports/median.png',plot.toBuffer('image/png'));
})().catch(e=>{console.error(e);process.exitCode=1})
