"use strict";
// Feasible Frobenius cost from the inverse-polar kernel.
// O(N^2) time and O(N) memory.
function feasibleCost(n,m){
 const N=n+2*m,H=2*N+1,a=new Float64Array(N),b=new Float64Array(N);
 let total=0,compensation=0;
 for(let i=1;i<=N;i++){
   const term=(1/Math.sin((2*i-.5)*Math.PI/H)+1/Math.sin((2*i-1.5)*Math.PI/H))/H;
   const y=term-compensation,next=total+y;compensation=(next-total)-y;total=next;a[i-1]=total;
 }
 for(let i=0;i<N;i++)b[i]=a[N-1-i];
 const s=Float64Array.from({length:N},(_,i)=>Math.sqrt(b[Math.min(N-m-1,Math.max(m,i))]));
 const D=Float64Array.from({length:2*N},(_,l)=>
   (1/Math.sin(Math.PI*(l+.5)/H)-1/Math.sin(Math.PI*(l-.5)/H))/H);
 let rowCost=0,central=0,full=0;
 for(let i=0;i<N;i++){
   let cross=0,c=0;
   for(let j=0;j<i;j++){
     const term=(D[i-j]+D[i+j+1])*s[j];
     const y=term-c,next=cross+y;c=(next-cross)-y;cross=next;
   }
   rowCost+=s[i]*s[i]*(D[0]+D[2*i+1])+2*s[i]*cross;
   full+=rowCost/N;
   if(i>=m&&i<N-m)central+=rowCost/n;
 }
 let mu=0,c=0;
 for(let k=1;k<=n;k++){
   const term=1/(2*n*Math.sin((k-.5)*Math.PI/(2*n+1)));
   const y=term-c,next=mu+y;c=(next-mu)-y;mu=next;
 }
 const lowerSq=mu*mu+.25-(mu*mu-.25)/(2*n+1);
 return {n,m,N,mu,lower:Math.sqrt(lowerSq),feasible:Math.sqrt(central),
  squaredExcess:central-mu*mu,fullCost:full,centralCost:central,
  crudeUpperSquared:N*full/n};
}
const results=[];
for(const n of [128,256,512,1024,4096,16384]){
 const m=Math.ceil(n/Math.log(n)**4);
 const r=feasibleCost(n,m);
 if(!Number.isFinite(r.feasible) ||
    r.centralCost+1e-8<r.lower*r.lower ||
    r.centralCost>r.crudeUpperSquared+1e-8)
   throw new Error("Feasible cost is outside the verified bounds.");
 results.push(r);
}
console.log(JSON.stringify(results,null,2));
