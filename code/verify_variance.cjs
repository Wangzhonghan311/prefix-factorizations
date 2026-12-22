"use strict";
// Prefix polar diagonal variance. No external dependencies.
// Run: node verify_variance.cjs
// Source: Wangzhonghan311/prefix-factorizations
// Baseline commit: 371694115e3645c04c1b5ca352da11f551e911c1

function kahanAdd(state, x) {
  const y=x-state.c, t=state.sum+y;
  state.c=(t-state.sum)-y; state.sum=t;
}
function statistics(n) {
  const H=2*n+1, accumulator={sum:0,c:0}, spectral={sum:0,c:0};
  let mean=0, m2=0;
  for(let i=1;i<=n;i++) {
    const delta=(1/Math.sin((2*i-.5)*Math.PI/H)
                +1/Math.sin((2*i-1.5)*Math.PI/H))/H;
    kahanAdd(accumulator,delta);
    const d=accumulator.sum-mean;
    mean+=d/i;
    m2+=d*(accumulator.sum-mean);
  }
  for(let k=1;k<=n;k++)
    kahanAdd(spectral,1/(2*n*Math.sin((k-.5)*Math.PI/H)));
  const mu=spectral.sum;
  const variance=m2/n;
  const formula=.25-(mu*mu-.25)/H;
  const lower=Math.sqrt(mu*mu+formula);
  const gap=formula/(lower+mu);
  return {n,mu,variance,formula,formulaError:variance-formula,
          meanError:mean-mu,lower,scaledGap:Math.log(n)*gap};
}
function directProfileError(n) {
  const H=2*n+1, accumulator={sum:0,c:0};
  let error=0;
  for(let i=1;i<=n;i++) {
    kahanAdd(accumulator,(1/Math.sin((2*i-.5)*Math.PI/H)
                       +1/Math.sin((2*i-1.5)*Math.PI/H))/H);
    const direct={sum:0,c:0};
    for(let k=1;k<=n;k++) {
      const theta=(2*k-1)*Math.PI/H;
      kahanAdd(direct,2*Math.sin(i*theta)**2/(H*Math.sin(theta/2)));
    }
    error=Math.max(error,Math.abs(accumulator.sum-direct.sum));
  }
  return error;
}
function gramError(n) {
  const H=2*n+1;
  const W=Array.from({length:n},(_,j)=>
    Array.from({length:n},(_,k)=>
      4*Math.cos((j+.5)*(2*k+1)*Math.PI/H)**2/H));
  let error=0;
  for(let k=0;k<n;k++) for(let l=0;l<n;l++) {
    let s=0;
    for(let j=0;j<n;j++) s+=W[j][k]*W[j][l];
    error=Math.max(error,Math.abs(s-((k===l?1:0)+2)/H));
  }
  return error;
}
let profileError=0, cosineGramError=0;
for(const n of [1,2,3,4,8,16,32,64,128])
  profileError=Math.max(profileError,directProfileError(n));
for(const n of [1,2,3,4,8,16,32])
  cosineGramError=Math.max(cosineGramError,gramError(n));
if(profileError>2e-12 || cosineGramError>2e-12)
  throw new Error("Independent finite formula check failed.");
console.log("n,mu,variance,exact_variance,formula_error,scaled_lower_gap");
let formulaError=0;
for(const n of [16,64,256,1024,4096,16384,65536,262144,1048576]) {
  const r=statistics(n);
  formulaError=Math.max(formulaError,Math.abs(r.formulaError));
  console.log([r.n,r.mu.toPrecision(16),r.variance.toPrecision(16),
    r.formula.toPrecision(16),r.formulaError.toExponential(4),
    r.scaledGap.toPrecision(16)].join(","));
}
if(formulaError>2e-11) throw new Error("Variance identity check failed.");
console.log(JSON.stringify({profileError,cosineGramError,formulaError,
  asymptoticLowerCoefficient:Math.PI/8}));
