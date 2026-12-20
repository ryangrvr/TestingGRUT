// Separate Version 5 membership and population audit. Run with Node.js.
function v5Audit() {
  function bin(n,p) {
    const w=Array(n+1).fill(0);w[0]=1;
    for(let t=0;t<n;t++){for(let i=t+1;i>0;i--)w[i]=(1-p)*w[i]+p*w[i-1];w[0]*=1-p;}
    return w;
  }
  const n=72, fee=.30, prep=3*n*fee+(3*Math.log(n+1)+Math.log(3))/4+.5;
  const m0=.65,m1=.50,hold=.98, copy=.90;
  const right=bin(n,m0), other=bin(n,m1);
  const queue=successes=>Math.max(0,Math.min(2,Math.floor((successes-prep)/25)));
  const sum=a=>a.reduce((x,y)=>x+y,0);
  const acceptance= p=>sum(bin(4,p).slice(2));
  const s0=acceptance(m0), s1=acceptance(m1);
  let a=0, funded=0, correctFunded=0, both=0, correctBoth=0, useful=0;
  for(let i=0;i<=n;i++)for(let j=0;j<=n;j++)for(let k=0;k<=n;k++){
    const weight=right[i]*other[j]*other[k], count=queue(i+j+k);
    const score=i>=j&&i>=k ? 1/(1+(i===j)+(i===k)) : 0;
    const retained = hold*score+(1-hold)/3;
    a+=weight*retained;funded+=weight*count;correctFunded+=weight*count*retained;
    if(count===2){both+=weight;correctBoth+=weight*retained;}
    useful+=weight*count*(copy*retained+(1-copy)/2*(1-retained));
  }
  function liquidity(p){
    let mass=[1], defaulted=0;
    for(let t=0;t<3*n;t++){
      const next=Array(t+2).fill(0);
      for(let k=0;k<=t;k++){
        if(160+10*k-3*t<3){defaulted+=mass[k];continue;}
        next[k+1]+=mass[k]*p(t);next[k]+=mass[k]*(1-p(t));
      }
      mass=next;
    }
    return {defaulted,meanSlots:sum(mass.map((val,i)=>val*queue(i)))};
  }
  const u0=liquidity(()=>m0).meanSlots,u1=liquidity(()=>m1).meanSlots;
  const t0=hold*copy+(1-hold)/3, t1=(1-t0)/2;
  const K=Array.from({length:3},(_,e)=>Array.from({length:3},(_,j)=>
    Array.from({length:3},(_,i)=>(j===e?s0:s1)*(j===i?t0:t1)*(i===e?u0:u1))));
  function growth(gamma,seed){
    let state=seed>>>0,e=0,v=[1/3,1/3,1/3],logNorm=0;
    function rand(){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)/4294967296;}
    for(let t=0;t<65000;t++){
      const w=K[e].map(row=>sum(row.map((x,i)=>x*v[i]))), z=sum(w);
      v=w.map(x=>x/z);
      if(t>=200)logNorm+=Math.log(z);
      if(rand()<gamma)e=(e+1+Math.floor(2*rand()))%3;
    }
    return logNorm/64800;
  }
  const learner=s0*useful+s1*(funded-useful);
  return {a,fundedAccuracy:correctFunded/funded,bothFundedAccuracy:correctBoth/both,
    worstDefault:liquidity(()=>.5).defaulted,
    defaultByAxis:[0,1,2].map(e=>liquidity(t=>t%3===e?m0:m1).defaulted),K0:K[0],learner,
    exponents:[0,.05,.10,.15,.2,.3,.5,1].map(gamma=>[
      gamma,[130319,123583,541942,981233].map(i=>growth(gamma,i))
    ])};
}
console.log(JSON.stringify(v5Audit(),null,2));
