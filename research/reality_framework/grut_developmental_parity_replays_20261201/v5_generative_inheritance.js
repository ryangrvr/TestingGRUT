// GRUT 5 finite generative inheritance replay. Run with Node.js.
const protocol = {
  "date": "30 November 2026",
  "study": "Three-axis acquired and copied registration in the classical parity fixture",
  "axes": 3,
  "slots": 2,
  "perAxisProbes": 72,
  "sampleScan": [
    12,
    24,
    36,
    48,
    60,
    72,
    84,
    96
  ],
  "matchedReceipt": 0.65,
  "offAxisReceipt": 0.5,
  "epsilonOverKT": 4,
  "probeWork": 0.3,
  "parentLatchSurcharge": 0.5,
  "parentRetention": 0.98,
  "copyFidelity": 0.9,
  "constructionWork": 8,
  "transferredLease": 16,
  "copyDebit": 1,
  "childAssayProbes": 4,
  "childAssayMinimumCredits": 2,
  "relayDefinition": [
    "First funded first-stage child, sampled without looking at orientation, completes the fresh four-pulse assay before founder is removed.",
    "That reader's attached face stays fixed. The held template can relax before docking new children, with the same retention and thermal alignment law.",
    "After removal, 216 new operating pulses on the held face earn fresh donor credits. A child's own 16-quantum lease fronts per-pulse costs.",
    "The 16-quantum lease must be restored before any excess can finance another child. Charge the same conservative counters and latch allowance as at the first stage.",
    "Compare an erased construction marker with the same read geometry, post-separation income and purchase charges. All second-stage purchases use only the separated reader's new surplus."
  ],
  "arms": [
    "Intact learned marker after final paid survey",
    "Erased or unregistered marker, uniform independently of target, same funds and costs",
    "Stale marker learned in an independently sampled previous survey targeting one of the other two axes. Compare to refreshed in the same paid current-round survey window.",
    "Exact information and work figures are model results. Cross a mean of one only for the funded finite-batch metric."
  ],
  "seed": 1521035701,
  "trials": 40000
};
function run(protocol) {
  const P = protocol;
  const log2 = Math.log2;
  const fail = message => { throw new Error(message); };
  const check = (on, message) => { if (!on) fail(message); };
  const close = (x, y, tol = 1e-10) => Math.abs(x-y) <= tol;
  const sum = values => values.reduce((a, b) => a+b, 0);
  const uniform = 1/3;
  const fee = P.probeWork;
  const lease = P.transferredLease;
  const cost = P.constructionWork + lease + P.copyDebit;
  const contrast = (3*P.copyFidelity-1)/2;
  const drift = P.parentRetention;
  const n = P.perAxisProbes;
  const axesParity = [
    [[0,1],[2,3]], [[0,2],[1,3]], [[0,3],[1,2]]
  ];
  const parity = (bits, edge) => bits[edge[0]] ^ bits[edge[1]];
  const receipt = [[], [], []];
  for (let target=0; target<3; target++) {
    for (let axis=0; axis<3; axis++) {
      for (const edge of axesParity[axis]) {
        let credits = 0;
        let mass = 0;
        for (let key=0; key<2; key++) {
          for (let word=0; word<8; word++) {
            const bits = [word&1, (word>>1)&1, (word>>2)&1];
            bits.push(bits[0]^bits[1]^bits[2]);
            const biased = parity(bits, axesParity[target][0]) === key;
            const weight = (biased ? P.matchedReceipt : 1-P.matchedReceipt)/8;
            mass += weight;
            if (parity(bits, edge) === key) credits += weight;
          }
        }
        check(close(mass, 1), "Parity packet not normalized");
        check(close(credits, target === axis ? P.matchedReceipt : P.offAxisReceipt),
              "Face alignment or parity identity failed");
        receipt[target][axis] = credits;
      }
    }
  }
  const match = receipt[0][0], other = receipt[0][1];
  function binomial(trials, prob) {
    const out = Array(trials+1).fill(0);
    out[0] = 1;
    for (let t=0; t<trials; t++) {
      for (let k=t+1; k>0; k--) out[k] = (1-prob)*out[k]+prob*out[k-1];
      out[0] *= 1-prob;
    }
    check(close(sum(out), 1), "Binomial mass changed");
    return out;
  }
  const s = sum(binomial(P.childAssayProbes, match).slice(P.childAssayMinimumCredits));
  function fixedCosts(perAxis) {
    return (3*Math.log(perAxis+1)+Math.log(3))/P.epsilonOverKT + P.parentLatchSurcharge;
  }
  const totalFees = perAxis => 3*perAxis*fee+fixedCosts(perAxis);
  const slots = liquid => liquid < cost ? 0 : Math.min(P.slots, Math.floor(liquid/cost));
  const moved = (accuracy, theta) => uniform+theta*(accuracy-uniform);
  const symmetricMI = p => {
    const entropy = x => x === 0 ? 0 : -x*log2(x);
    return log2(3)-entropy(p)-entropy(1-p)-(1-p);
  };
  function survey(perAxis, extra = 0) {
    const x = binomial(perAxis, match), y = binomial(perAxis, other);
    const expenses = totalFees(perAxis)+extra;
    let mass = 0, a = 0, funded = 0, chosen = 0, readyOne = 0, readyTwo = 0, firstCorrect = 0;
    let weightedMarker = 0, work = 0;
    for (let k=0; k<=perAxis; k++) {
      for (let l=0; l<=perAxis; l++) {
        for (let m=0; m<=perAxis; m++) {
          const weight = x[k]*y[l]*y[m];
          mass += weight;
          const best = Math.max(k,l,m);
          const ties = (k===best) + (l===best) + (m===best);
          const correct = k===best ? 1/ties : 0;
          const purchased = slots(k+l+m-expenses);
          const marker = moved(correct, drift);
          const p = moved(marker, contrast);
          a += weight*correct;
          work += weight*(k+l+m-expenses);
          funded += weight*purchased;
          chosen += weight*purchased*p;
          weightedMarker += weight*purchased*marker;
          if (purchased >= 1) {
            readyOne += weight;
            firstCorrect += weight*p;
          }
          if (purchased >= 2) readyTwo += weight;
        }
      }
    }
    check(close(mass, 1), "Survey mass changed");
    check(close(funded, readyOne + readyTwo), "Budget decomposition failed");
    const p = funded > 0 ? chosen/funded : null;
    const aFunded = funded > 0 ? weightedMarker/funded : null;
    const old = (1-moved(a, drift*contrast))/2;
    const f = funded/P.slots;
    const infoM = aFunded === null ? null : symmetricMI(aFunded);
    const infoJ = p === null ? null : symmetricMI(p);
    if (infoM !== null) check(infoM+1e-12 >= infoJ, "Data processing failed");
    return { perAxis, fees:expenses, netMean:work, a, aFunded, f, readyOne, readyTwo,
             firstCorrect, p, s, infoM, infoJ, pThreshold: f>0 ? 1/(P.slots*f*s) : null,
             expectation:chosen*s, erased:funded*s/3, staleMatched:funded*old*s, staleP:old };
  }
  const scan = P.sampleScan.map(perAxis => survey(perAxis));
  const base = scan.find(row=>row.perAxis === n);
  // Cash thresholds move only at integer receipt counts.
  const costFrontier = Array.from({length:7}, (_, i) => {
    const extra = Math.ceil(base.fees)-base.fees + i;
    return [extra, survey(n,extra-1e-8).expectation, survey(n,extra+1e-8).expectation];
  });
  const premadePacketFreeEnergyKT =
    P.epsilonOverKT + Math.log1p(Math.exp(-P.epsilonOverKT)) +
    2*Math.LN2 + match*Math.log(match)+(1-match)*Math.log1p(-match);
  const logOdds = Math.log(2*P.copyFidelity/(1-P.copyFidelity));
  const rampRelease = Math.log((Math.exp(logOdds)+2)/3);
  const copyWork = logOdds*P.copyFidelity-rampRelease;
  check(close(copyWork/Math.LN2, symmetricMI(P.copyFidelity)), "Copy work normalization failed");
  check(P.copyDebit*P.epsilonOverKT >= logOdds+1, "Reserved copy invoice omits its switch and latch allowance");
  function focus(prob, correctReadFace) {
    const length = 3*n;
    let dist = [1];
    for (let t=0; t<length; t++) {
      const next = Array(t+2).fill(0);
      for (let k=0; k<=t; k++) {
        if (lease + k - t*fee + 1e-10 < fee) continue;
        next[k] += dist[k]*(1-prob);
        next[k+1] += dist[k]*prob;
      }
      dist = next;
    }
    const funded = Array(P.slots+1).fill(0);
    for (let k=0; k<=length; k++) funded[slots(k-totalFees(n))] += dist[k];
    const survival = sum(funded);
    const markerGivenRight = moved(correctReadFace ? 1 : 0, drift);
    function any(success) {
      return sum(funded.map((mass, count) => mass*(1-(1-s*success)**count)));
    }
    const intactAny = markerGivenRight*any(P.copyFidelity)+(1-markerGivenRight)*any((1-P.copyFidelity)/2);
    const erasedAny = (any(P.copyFidelity)+2*any((1-P.copyFidelity)/2))/3;
    return {survival, funded, intactAny, erasedAny};
  }
  const full = focus(match, true), blind = focus(other, false);
  const relay = {firstMilestone:base.firstCorrect*s, correctReader:full,
                 offAxisReader:blind, intactChain:base.firstCorrect*s*full.intactAny,
                 erasedChain:base.firstCorrect*s*full.erasedAny};

  // Independent trial check with no target label passed to the marker or budget update.
  let state = P.seed >>> 0;
  function random() {
    state ^= state<<13;
    state ^= state>>>17;
    state ^= state<<5;
    return (state>>>0)/4294967296;
  }
  function sampleCounts(environment) {
    const counts = [0,0,0];
    for (let k=0; k<n; k++) {
      for (let p=0; p<3; p++) if (random() < receipt[environment][p]) counts[p]++;
    }
    return counts;
  }
  function latch(scores) {
    const best = Math.max(...scores);
    const winners = [0,1,2].filter(arm=>scores[arm] === best);
    return winners[Math.floor(random()*winners.length)];
  }
  const drop = mark => random()<drift ? mark : Math.floor(3*random());
  function dock(mark, u) {
    if (u<P.copyFidelity) return mark;
    return (mark+(u < (1+P.copyFidelity)/2 ? 1 : 2)) % 3;
  }
  const tallies = [0,0,0];
  const squareDelta = [0,0];
  let firstPass = 0, both = 0, erasedAfter = 0, funding = 0;
  for (let run=0; run<P.trials; run++) {
    const E = Math.floor(3*random());
    const previous = (E+1+Math.floor(2*random()))%3;
    const samples = sampleCounts(E);
    const bought = slots(sum(samples)-base.fees);
    funding += bought;
    const marks = [drop(latch(samples)), Math.floor(3*random()), drop(latch(sampleCounts(previous)))];
    const events = [0,0,0];
    let firstFace, firstWork;
    for (let i=0; i<bought; i++) {
      const u = random(), w = random(); // s is the binomial probability for four independent fresh pulses.
      for (let a=0; a<3; a++) {
        const J = dock(marks[a],u);
        if (J === E && w<s) events[a]++;
        if (a===0 && i===0) { firstFace = J; firstWork = w<s; }
      }
    }
    for (let a=0; a<3; a++) tallies[a] += events[a];
    squareDelta[0] += (events[0]-events[1])**2;
    squareDelta[1] += (events[0]-events[2])**2;
    if (firstFace !== E || !firstWork) continue;
    firstPass++;
    // The old parent is no longer used. The new reader has its own 16-quantum lease.
    let k = 0, completed = true;
    for (let t=0; t<3*n; t++) {
      if (lease+k-t*fee+1e-10 < fee) { completed = false; break; }
      if (random() < receipt[E][firstFace]) k++;
    }
    const next = completed ? slots(k-base.fees) : 0;
    const held = drop(firstFace), randomized = Math.floor(3*random());
    let intact = false, erased = false;
    for (let t=0; t<next; t++) {
      const u = random(), w = random();
      intact ||= dock(held,u) === E && w<s;
      erased ||= dock(randomized,u) === E && w<s;
    }
    if (intact) both++;
    if (erased) erasedAfter++;
  }
  const means = tallies.map(x=>x/P.trials);
  const expected = [base.expectation, base.erased, base.staleMatched];
  // A check on deterministic computations using independently constructed sample paths.
  for (let i=0; i<3; i++) check(close(means[i],expected[i],.025), "Survey trial check failed");
  check(close(both/P.trials,relay.intactChain,.025), "Intact relay trial check failed");
  check(close(erasedAfter/P.trials,relay.erasedChain,.025), "Erased relay trial check failed");
  const controls = { n:P.trials, funding, tallies, means, firstPass, both, erasedAfter,
    pairedSE:squareDelta.map((q,i) => Math.sqrt((q/P.trials-(means[0]-means[i+1])**2)/(P.trials-1))) };
  return {base, scan, costFrontier, ledger:{creditLine:totalFees(n), logOdds, rampRelease, copyWork, premadePacketFreeEnergyKT, childCost:cost},
          idealFano:symmetricMI(.5), exampleThreshold:1/(2*.85*.85),
          exampleFano:symmetricMI(1/(2*.85*.85)), currentFano:symmetricMI(base.pThreshold),
          copyThreshold:(1+2*(base.pThreshold-uniform)/(base.aFunded-uniform))/3, receipt, relay, controls};
}
console.log(JSON.stringify(run(protocol),null,2));
