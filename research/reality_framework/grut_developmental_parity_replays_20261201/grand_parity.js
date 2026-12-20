// GRUT stationary parity replay. Run with Node.js.
const protocol = {
  "title": "GRUT stationary parity lifecycle, first end-to-end test",
  "date": "30 November 2026",
  "starts": 192,
  "horizon": 10000,
  "cassetteStock": 160,
  "donorStock": 35200,
  "seed": 2262093179,
  "switching": 0.0006666666666666666,
  "ticksPerSurvey": 216,
  "pilot": 36,
  "pilotThreshold": 21,
  "initialWorkUnits": 250,
  "workUnitsPerQuantum": 10,
  "receiptValue": 10,
  "feePerPulse": 3,
  "lease": 160,
  "rawGroupFee": 10,
  "bondFee": 10,
  "deadEndRelease": 2,
  "copyFee": 10,
  "assayPulses": 4,
  "assayMinimumReceipts": 2,
  "assayEndFee": 8,
  "ordinaryResetBill": 40,
  "pilotResetBill": 10,
  "inheritRetention": 0.98,
  "copyFidelity": 0.9,
  "targetReceipt": 0.65,
  "policies": [
    "adaptive",
    "fixed inheritance",
    "always survey",
    "erased template"
  ],
  "architecture": [
    "Cassette is a supplied local dock with a random membership draw from ungrouped raw parts.",
    "Four independent three-switch groups, neutral compatible parity edges with valence two. Dead-end releases and recurrent bonds are paid.",
    "Cycle edge differences provide even parity from the four free coordinates of the protected sector.",
    "Assay admits by actual receipts only. A local 36-pulse pilot chooses continued inherited operation or survey. The environment evolves independently.",
    "All cassettes, including the seed, pay the same assembly and 16-quantum operating-lease rule.",
    "Two separate regimes, fixed target and Markov target jumps. A witness requires raw assembly, no supplied target, two local reversal-triggered surveys along an ancestry and fresh successful inherited operation."
  ]
};
function runGrand(P) {
  const A=(pass,msg)=>{ if(!pass) throw Error(msg); };
  const checkNear=(a,b)=>Math.abs(a-b)<1e-10;
  const quantum=P.workUnitsPerQuantum;
  const packageCost=P.lease+4*P.rawGroupFee+4*P.bondFee+P.copyFee;
  A(packageCost===P.initialWorkUnits,"Seed and daughter purchase mismatch");
  A((P.ticksPerSurvey-P.pilot)%3===0 && P.ticksPerSurvey%3===0,"Survey cannot balance exposure");
  const cyclePairs=[[0,1],[1,2],[2,3],[3,0]];
  const masks=[[0,1],[0,2],[0,3]];
  const bit=(x,i)=>(x>>i)&1;
  const pads=u=>cyclePairs.map(([i,j])=>bit(u,i)^bit(u,j));
  const parity=(z,a)=>z[masks[a][0]]^z[masks[a][1]];
  const words=Array.from({length:3},(_,e)=>[0,1].map(q=>
    [0,1].map(agree=>Array.from({length:16},(_,i)=>i)
      .filter(u=>Number(parity(pads(u),e)===q)===agree))));
  let gapFields;
  function verifyPhysicalInterface(){
    for(const u of Array.from({length:16},(_,i)=>i)){
      const z=pads(u);
      A((z[0]^z[1]^z[2]^z[3])===0,"Cycle differences not even");
    }
    for(let e=0;e<3;e++){
      const singles=Array.from({length:2},()=>[0,0,0,0]), credits=[0,0,0];
      for(const q of [0,1])for(const agree of [0,1]){
        const bin=words[e][q][agree];
        A(bin.length===8,"Source packet configuration count changed");
        const p=(agree ? P.targetReceipt : 1-P.targetReceipt)/16;
        for(const u of bin){
          const z=pads(u);
          for(let a=0;a<3;a++)if(parity(z,a)===q)credits[a]+=p;
          for(let j=0;j<4;j++)singles[q][j]+=2*p*z[j];
        }
      }
      for(let a=0;a<3;a++)A(checkNear(credits[a],e===a ? P.targetReceipt : .5),"Hidden-axis interference");
      A(singles.flat().every(x=>checkNear(x,.5)),"A single pad leaks the key");
    }
    // Pinned cycle, purely logical cycle and logically grounded path, at the same contact budget.
    const controls=[cyclePairs.map(([a,b])=>[a,0,b,0]),
      cyclePairs.map(([a,b])=>[a,1,b,1]),
      [...cyclePairs.slice(0,3).map(([a,b])=>[a,1,b,1]),[3,1,0,0]]];
    gapFields=controls.map(edge=>{
      let minimum=Infinity, next=Infinity, number=0, sectors=new Set();
      for(let word=0;word<4096;word++){
        const p=Array.from({length:4},(_,i)=>bit(word,3*i));
        const x=Array.from({length:4},(_,i)=>bit(word,3*i+1)^bit(word,3*i+2));
        const ports=[p,x];
        let e=10*p.reduce((s,y)=>s+y,0);
        for(const [i,a,j,b] of edge)e+=ports[a][i]^ports[b][j];
        if(e<minimum){next=minimum;minimum=e;number=0;sectors=new Set();}
        if(e===minimum){number++;sectors.add(x.join(""));}
        else if(e<next)next=e;
      }
      return [number,sectors.size,next-minimum];
    });
    A(JSON.stringify(gapFields)===JSON.stringify([[256,16,12],[32,2,2],[16,1,1]]),"Geometry controls changed");
  }
  verifyPhysicalInterface();
  function generator(seed){
    let word=(seed>>>0)||1;
    return ()=>{ word^=word<<13;word^=word>>>17;word^=word<<5; return (word>>>0)/4294967296; };
  }
  function draws(seed, hazard){
    const rand=generator(seed^0x4b1725c0);
    let e=Math.floor(3*rand()), epoch=0;
    const eBuf=new Uint8Array(P.horizon), epochBuf=new Uint16Array(P.horizon), events=[[0,e]];
    for(let tick=0;tick<P.horizon;tick++){
      if(tick>0 && rand()<hazard){e=(e+1+Math.floor(2*rand()))%3; epoch++; events.push([tick,e]);}
      eBuf[tick]=e;epochBuf[tick]=epoch;
    }
    return {eBuf,epochBuf,events};
  }
  const sixPairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
  function history(seed, schedule, policy){
    const random=generator(seed);
    let donors=P.donorStock, expenses=0, exported=0, circulating=0;
    const items=[0,1,2].map(()=>Array.from({length:4*P.cassetteStock},(_,i)=>i));
    const nodes=[], events=[];
    let born=0, closed=0, backtracks=0, pulses=0, harvested=0, surveys=0, triggered=0, confirmed=0;
    let validOffAxis=0, offAxisPass=0, passed=0, full=0, best=null, maxDepth=0;
    function uniform(n){return Math.floor(n*random());}
    function take(pool){
      A(pool.length>0,"Part stock exhausted ahead of cassette stock");
      const i=uniform(pool.length), out=pool[i];pool[i]=pool[pool.length-1];pool.pop();
      return out;
    }
    function pay(node,amount){
      if(node.cash<amount)return false;
      node.cash-=amount;circulating-=amount;expenses+=amount;
      return true;
    }
    function stop(node,outcome){
      exported+=node.cash;circulating-=node.cash;node.cash=0;
      node.stage="end";node.outcome=outcome;
    }
    function install(parent,idx,tick){
      if(nodes.length>=P.cassetteStock)return null;
      if(parent && parent.cash<P.lease+packageCost)return null;
      if(parent){parent.cash-=packageCost;circulating-=packageCost;}
      const inherited=!!parent;
      let mark=parent?parent.share:uniform(3);
      if(parent && policy==="erased template")mark=uniform(3);
      const face=parent && random()>=P.copyFidelity ? (mark+1+uniform(2))%3 : mark;
      const node={id:nodes.length, p:parent?parent.id:null, depth:parent?parent.depth+1:0,
        stage:"raw",cash:packageCost,groups:[],edges:[],deg:[0,0,0,0],
        axis:face,inherited,readAxis:face,ref:parent?parent.ref:null,
        chain:parent?parent.chain:[],pending:parent?parent.recovery:null,
        children:[],n:0,total:0,scores:[0,0,0],pilot:false,usedStock:false,
        bornAt:tick,atAssay:null,verdict:null};
      nodes.push(node);circulating+=packageCost;born++;
      A(pay(node,P.copyFee),"Copy purchase failed");
      if(parent)parent.children.push(node.id);
      return node;
    }
    function pulse(node,axis,e){
      if(donors===0){stop(node,"donor stock");return null;}
      if(!pay(node,P.feePerPulse)){stop(node,"liquidity");return null;}
      donors--;pulses++;
      const q=uniform(2), agree=Number(random()<P.targetReceipt);
      const u=words[e][q][agree][uniform(8)];
      // The physical gauge coordinates follow the actual cycle grown from the raw bonds.
      const gauge=[0,0,0,0];
      for(let i=0;i<4;i++)gauge[node.order[i]]=bit(u,i);
      const z=node.order.map((index,i)=>gauge[index]^gauge[node.order[(i+1)%4]]);
      // Operative controller receives this work bit alone.
      const paid=Number(parity(z,axis)===q);
      if(paid){node.cash+=P.receiptValue;circulating+=P.receiptValue;harvested++;}
      return paid;
    }
    function step(node,e,epoch,tick,spawn){
      if(node.stage==="raw"){
        if(!pay(node,P.rawGroupFee)){stop(node,"construction liabilities");return;}
        node.groups.push(items.map(take));
        if(node.groups.length===4)node.stage="bond";
        return;
      }
      if(node.stage==="bond"){
        const possible=sixPairs.filter(([i,j])=>node.deg[i]<2&&node.deg[j]<2
          &&!node.edges.some(([a,b])=>a===i&&b===j));
        if(possible.length===0){
          if(!pay(node,P.deadEndRelease)){stop(node,"construction liabilities");return;}
          const [i,j]=node.edges.splice(uniform(node.edges.length),1)[0];
          node.deg[i]--;node.deg[j]--;backtracks++;
          return;
        }
        if(!pay(node,P.bondFee)){stop(node,"construction liabilities");return;}
        const [i,j]=possible[uniform(possible.length)];
        node.edges.push([i,j]);node.deg[i]++;node.deg[j]++;
        if(node.edges.length===4){
          A(node.deg.every(d=>d===2),"Four lugs did not close a cycle");
          const seen=new Set([0]);
          for(let t=0;t<4;t++)for(const [x,y] of node.edges)
            if(seen.has(x)||seen.has(y)){seen.add(x);seen.add(y);}
          A(seen.size===4,"Disconnected protected cycle");
          const order=[0];
          while(order.length<4){
            const end=order.at(-1);
            const pair=node.edges.find(([x,y])=>
               x===end&&!order.includes(y)||y===end&&!order.includes(x));
            A(!!pair,"Cycle traversal stopped early");
            order.push(pair[0]===end?pair[1]:pair[0]);
          }
          node.order=order;
          closed++;node.stage="assay";node.closedAt=tick;
        }
        return;
      }
      if(node.stage==="assay"){
        if(node.n===0){node.atAssay=e;node.assayEpoch=epoch;}
        const hit=pulse(node,node.readAxis,e);
        if(hit===null)return;
        node.total+=hit;node.n++;
        if(node.n<P.assayPulses)return;
        if(!pay(node,P.assayEndFee)){stop(node,"liquidity");return;}
        const ok=node.total>=P.assayMinimumReceipts;
        const stationary=node.assayEpoch===epoch;
        const suitable=stationary && node.readAxis===e;
        node.verdict={ok,suitable,at:tick};
        if(stationary&&!suitable){validOffAxis++;if(ok)offAxisPass++;}
        if(!ok){stop(node,"assay");return;}
        passed++;maxDepth=Math.max(maxDepth,node.depth);
        if(suitable)full++;
        if(node.pending && suitable && node.pending.epoch===epoch
           &&!node.chain.some(x=>x.epoch===epoch)){
          const proof={...node.pending,child:node.id,childDepth:node.depth,
            freshCredits:node.total,acceptedAt:tick,earlierRetired:nodes[node.p].stage==="end"};
          node.chain=[...node.chain,proof];confirmed++;
          if(!best || node.chain.length>best.chain.length ||
            node.chain.length===best.chain.length&&node.depth>best.depth){
            const ancestors=[];let p=node;
            while(p){ancestors.push({id:p.id,born:p.bornAt,bonded:p.closedAt,edges:p.edges,
             rawSwitches:p.groups,operating:p.verdict,earnedPurchase:p.feesToChildren||0});p=p.p===null?null:nodes[p.p];}
            best={seed,depth:node.depth,chain:node.chain,ancestors:ancestors.reverse()};
          }
        }
        node.n=0;node.total=0;node.stage="operate";
        node.mode=!node.inherited||policy==="always survey" ? "survey":
          policy==="fixed inheritance" ? "hold":"pilot";
        node.pilot=node.mode==="pilot";
        return;
      }
      if(node.stage==="operate"){
        const a=node.mode==="survey" ? node.n%3 : node.readAxis;
        const hit=pulse(node,a,e);
        if(hit===null)return;
        node.n++;node.total+=hit;
        if(node.mode==="survey")node.scores[a]+=hit;
        if(node.mode==="pilot" && node.n===P.pilot){
          node.mode=node.total<P.pilotThreshold?"survey":"hold";
          if(node.mode==="survey"){
            node.surveyAt=tick;node.pilotCredits=node.total;
            if(node.ref && node.readAxis===node.ref.axis && node.ref.epoch<epoch && node.ref.axis!==e){
              node.mismatch={from:node.readAxis,decisionTick:tick,observed:node.total,decisionEpoch:epoch};
              triggered++;
            }
          }
        }
        if(node.n<P.ticksPerSurvey)return;
        const reset=P.ordinaryResetBill+P.pilotResetBill*Number(node.pilot);
        if(!pay(node,reset)){stop(node,"liquidity");return;}
        if(node.mode==="survey"){
          surveys++;
          const best=Math.max(...node.scores), winners=[0,1,2].filter(i=>node.scores[i]===best);
          node.axis=winners[uniform(winners.length)];
          node.ref={axis:e,epoch};
          if(node.mismatch && node.axis===e && node.mismatch.decisionEpoch===epoch){
            node.recovery={...node.mismatch, to:node.axis,parent:node.id, surveyEnd:tick,epoch,
              surplus:(node.cash-P.lease)/quantum};
          }
        }
        node.share=random()<P.inheritRetention?node.axis:uniform(3);
        node.stage="sponsor";node.windowDone=true;
        node.feesToChildren=0;
        node.finishedFace=node.readAxis;
        node.finishAxis=e;
        return;
      }
      if(node.stage==="sponsor"){
        if(node.children.length===2 || node.cash<P.lease+packageCost){stop(node,"window done");return;}
        const child=install(node,node.children.length,tick);
        if(!child){node.usedStock=true;stop(node,"cassette stock");return;}
        node.feesToChildren+=packageCost/quantum;spawn.push(child);
        return;
      }
      A(false,"Dispatch state unavailable");
    }
    let active=[install(null,0,0)], ticks=0;
    for(;ticks<P.horizon&&active.length;ticks++){
      const e=schedule.eBuf[ticks], epoch=schedule.epochBuf[ticks];
      const spawned=[], retained=[];
      for(const node of active){
        step(node,e,epoch,ticks,spawned);
        if(node.stage!=="end")retained.push(node);
      }
      active=retained.concat(spawned);
      A(circulating+expenses+exported+P.receiptValue*(donors+pulses-harvested)
       ===packageCost+P.receiptValue*P.donorStock,"Energy ledger failed");
    }
    A(nodes.reduce((s,x)=>s+x.cash,0)===circulating,"Circulating balance mismatch");
    const trialNodes=nodes.filter(n=>n.windowDone&&n.outcome&&!n.usedStock&&
      n.children.every(i=>nodes[i].verdict||nodes[i].outcome&&nodes[i].outcome!=="donor stock"));
    let observed=0, successful=0, suitable=0;
    for(const n of trialNodes){
      observed++;
      successful+=n.children.filter(i=>nodes[i].verdict?.ok).length;
      suitable+=n.children.filter(i=>nodes[i].verdict?.ok&&nodes[i].verdict?.suitable).length;
    }
    if(best)best.envHistory=schedule.events.filter(([t])=> t<=best.chain.at(-1).acceptedAt);
    return {born,closed,backtracks,pulses,harvested,surveys,triggered,confirmed,
      validOffAxis,offAxisPass,passed,full,maxDepth,clockTicks:ticks,
      observed,successful,suitable,gotTo4:Number(maxDepth>=4),exhausted:Number(born===P.cassetteStock),
      twoRecoveries:Number(!!best&&best.chain.length>=2),best};
  }
  const collected=[];
  for(const [tag,hazard,policies] of [["steady",0,["adaptive"]],["reversing",P.switching,P.policies]]){
    for(const policy of policies){
      let best=null;const aggregate={}, starts=[];
      for(let i=0;i<P.starts;i++){
        const seed=(P.seed+Math.imul(i,0x9e3779b9))>>>0;
        const h=history(seed,draws(seed,hazard),policy);
        starts.push([h.observed,h.suitable]);
        for(const [name,value] of Object.entries(h))if(typeof value==="number")
          aggregate[name]=(aggregate[name]||0)+value;
        if(h.best&&(!best||h.best.chain.length>best.chain.length||
             h.best.chain.length===best.chain.length&&h.best.depth>best.depth)) best=h.best;
      }
      const mean=aggregate.suitable/aggregate.observed;
      const se=Math.sqrt(starts.reduce((s,[windows,offspring])=>s+(offspring-mean*windows)**2,0)
        *P.starts/(P.starts-1))/aggregate.observed;
      collected.push({tag,policy,aggregate,acceptedPerWindow:aggregate.successful/aggregate.observed,
        fullPerWindow:mean,cluster95:[mean-1.96*se,mean+1.96*se],best});
    }
  }
  return {geometryControls:gapFields, collected};
}
console.log(JSON.stringify(runGrand(protocol),null,2));
