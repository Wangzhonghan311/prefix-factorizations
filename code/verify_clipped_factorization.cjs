"use strict";
// Run: node code/verify_clipped_factorization.cjs
// Full-matrix check of the clipped polar construction; no dependencies.
function matrixCheck(n,m){
 const N=n+2*m,H=2*N+1;
 const V=Array.from({length:N},()=>new Float64Array(N));
 const sigma=new Float64Array(N);
 for(let k=0;k<N;k++){
   const theta=(2*k+1)*Math.PI/H;sigma[k]=1/(2*Math.sin(theta/2));
   for(let i=0;i<N;i++)V[i][k]=2*Math.cos((i+.5)*theta)/Math.sqrt(H);
 }
 function power(e){
   const M=Array.from({length:N},()=>new Float64Array(N));
   for(let i=0;i<N;i++)for(let j=0;j<N;j++){
     let z=0;for(let k=0;k<N;k++)z+=V[i][k]*Math.pow(sigma[k],e)*V[j][k];
     M[i][j]=z;
   }return M;
 }
 const A=power(1),Ar=power(.5),Ai=power(-.5),K=power(-1);
 const b=Float64Array.from({length:N},(_,i)=>A[i][i]);
 const g=Float64Array.from({length:N},(_,i)=>b[Math.min(N-m-1,Math.max(m,i))]);
 const s=Float64Array.from(g,Math.sqrt);
 const R=Array.from({length:N},(_,i)=>Float64Array.from({length:N},(_,j)=>Ar[i][j]/s[j]));
 const L=Array.from({length:N},()=>new Float64Array(N));
 for(let j=0;j<N;j++){
   let total=0;for(let i=0;i<N;i++){total+=s[i]*Ai[i][j];L[i][j]=total;}
 }
 let productError=0,columnError=0,fullCost=0,centralCost=0,base=0,correction=0,kernelError=0,energy=0;
 for(let i=0;i<N;i++){
   let rowSq=0;
   for(let j=0;j<N;j++){
     rowSq+=L[i][j]*L[i][j];
     let z=0;for(let k=0;k<N;k++)z+=L[i][k]*R[k][j];
     productError=Math.max(productError,Math.abs(z-(i>=j?1:0)));
   }
   fullCost+=rowSq/N;
   if(i>=m&&i<N-m)centralCost+=rowSq/n;
   base+=b[i]*g[i]/N;
 }
 for(let j=m;j<N-m;j++){
   let z=0;for(let i=0;i<N;i++)z+=R[i][j]**2;
   columnError=Math.max(columnError,Math.abs(z-1));
 }
 const DH=l=>1/Math.sin(Math.PI*(l+.5)/H)-1/Math.sin(Math.PI*(l-.5)/H);
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   kernelError=Math.max(kernelError,Math.abs(K[i][j]-(DH(i-j)+DH(i+j+1))/H));
   if(i<j){
     const G=N-Math.max(i,j);
     correction-=G*K[i][j]*(s[i]-s[j])**2/N;
     energy+=(s[i]-s[j])**2/(i-j)**2;
   }
 }
 const mu=sigma.reduce((a,x)=>a+x,0)/N;
 return {n,m,N,productError,columnError,kernelError,
  traceError:fullCost-base-correction,base,correction,energy,
  fullCost,centralCost,muAmbient:mu,
  upperSquared:N*fullCost/n,
  kernelEnergyBound:2*Math.PI*energy};
}
const results=[];
for(const [n,m] of [[2,1],[4,1],[8,2],[16,2],[32,1],[64,1],[128,1]]){
 const r=matrixCheck(n,m);
 if(Math.max(r.productError,r.columnError,r.kernelError,Math.abs(r.traceError))>2e-10)
   throw new Error("Finite construction identity failed.");
 if(r.correction>r.kernelEnergyBound+2e-10)
   throw new Error("Kernel energy bound failed.");
 results.push(r);
}
console.log(JSON.stringify(results,null,2));
