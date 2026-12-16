"use strict";
// Node.js 18+. Exhaustive finite identities; no external dependencies.
const n=5, q=3, edges=[];
for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) edges.push([i,j]);
function equal(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error("verification failed");}
function flows(list){
  let total=0;
  for(let mask=0;mask<2**list.length;mask++){
    const parent=Array.from({length:n},(_,i)=>i);
    let components=n,used=0;
    function root(i){while(parent[i]!==i)i=parent[i];return i;}
    for(let i=0;i<list.length;i++) if(mask&(1<<i)){
      used++;const a=root(list[i][0]),b=root(list[i][1]);
      if(a!==b){parent[a]=b;components--;}
    }
    total+=(-1)**(list.length-used)*q**(used-n+components);
  }
  return total;
}
const u=Array(11).fill(0),r=Array(11).fill(0),z=Array(5).fill(0);
for(let mask=0;mask<2**edges.length;mask++){
  const list=edges.filter((_,i)=>mask&(1<<i)), marked=[...list,[0,1]];
  let raw=0,signed=0;
  for(let code=0;code<q**n;code++){
    let v=code;
    const label=Array.from({length:n},()=>{const c=v%q;v=Math.floor(v/q);return c;});
    const T=(i,j)=>q*Number(label[i]===label[j])-1;
    const m=list.reduce((v,[i,j])=>v*T(i,j),1);
    raw+=m;signed+=m*T(0,1);
  }
  const f=flows(list),g=flows(marked),j=list.length;
  equal([raw,signed],[q**n*f,q**n*g]); u[j]+=f*f; r[j]+=g*g;
  const deg=Array(n).fill(0);
  for(const [a,b] of marked){deg[a]++;deg[b]++;}
  if(deg.every(d=>d===0||d===2))z[j]+=g*g;
}
equal(u,[1,0,0,40,60,168,520,600,540,160,576]);
equal(r,[0,4,12,36,220,588,1164,2116,2064,1632,1024]);
equal(z,[0,4,12,24,40]);
function less(a,b,c,d){
  if(BigInt(a)*BigInt(d)>=BigInt(c)*BigInt(b))throw Error("fraction inequality");
}
less(729,772,1,1);less(64,81,1,1);
less(1,250,1245*150-512*364,512*150);
less(1,40,31*4500-4*(2082*9+32*500),4*4500);
const fac=k=>{let f=1n;for(let i=1n;i<=BigInt(k);i++)f*=i;return f;};
function expLower(a,b,k){
  const den=b**BigInt(k)*fac(k);let num=0n;
  for(let j=0;j<=k;j++)num+=a**BigInt(j)*b**BigInt(k-j)*(fac(k)/fac(j));
  return [num,den];
}
const [x,y]=expLower(347n,500n,6);less(2,1,x,y);
const [v,w]=expLower(2n,1n,9);
const remNum=2n**10n*11n, remDen=9n*fac(10);
less(v*remDen+remNum*w,w*remDen,37,5);
console.log("Passed all 1024 support graphs and 243 labelings per graph.");
console.log("Both signed and unsigned coefficient tables and all rate bounds passed.");
