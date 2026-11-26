// brownian-general.js — Run with Node.js 18+ (no external packages).

// z is the square root of the dimensionless resetting rate s. The floating-point

// roots below locate the contacts. The integer interval bounds certify existence.

function bisect(f,l,h) {
  let v=f(l); if(v===0)return l; if(f(h)===0)return h;
  if(v*f(h)>0)throw Error("missing sign change");
  for(let n=0;n<70;n++){const m=(l+h)/2;if(m===l||m===h)break;
    const w=f(m);if(w===0)return m;if((w<0)===(v<0))l=m;else h=m;}
  return (l+h)/2;
}
function ratio(d,b,z,a) {
  if(z===0)return 1;
  return (a+1/z**2)*2/(1-d*d)*Math.exp((1-b)*z)
    *Math.expm1(-(1-d)*z)*Math.expm1(-(1+d)*z)/(1+Math.exp(-2*b*z));
}
function slope(d,b,z,a) {
  const t=Math.exp(-2*b*z);
  return 1-b+(1-d)/Math.expm1((1-d)*z)+(1+d)/Math.expm1((1+d)*z)
    +2*b*t/(1+t)-2/(z*(1+a*z*z));
}
function wells(d,b,a) {
  return [[3,5],[38,50]].map(([l,h])=>{
    const z=bisect(t=>slope(d,b,t,a),l,h);return [z,z*z,ratio(d,b,z,a)];
  });
}
function doublePoint() {
  const d=.6,b=.9999;
  const a=bisect(x=>{const w=wells(d,b,x);return w[1][2]-w[0][2]},.235,.239);
  const w=wells(d,b,a);const top=bisect(z=>slope(d,b,z,a),7,23);
  return {d,b,a,low:w[0],high:w[1],barrier:[top,top*top,ratio(d,b,top,a)],a0:(b*b-(1+d*d)/6)/2};
}

function localWait(u,q){return (q-(1+u)/6)/2;}
function upperRoot(u){return (1+u+Math.sqrt((9+14*u+9*u*u)/15))/2;}
function coeff(u,q,n){
  let prev=0;for(let j=0;j<n;j++)prev+=u**j;
  return (prev+u**n)/((n+1)*(2*n+1))+2*localWait(u,q)*prev-q**n;
}
const uAlg=(11-4*Math.sqrt(7))/3;
const uT=bisect(u=>coeff(u,upperRoot(u),3),0,uAlg);
function seriesContact(u,q,s){
  let g=0,gp=0,fac=2;
  for(let n=2;n<=15;n++){
    fac*=(2*n-1)*2*n;
    const dn=coeff(u,q,n)/fac;
    g+=dn*s**(n-2);if(n>2)gp+=(n-2)*dn*s**(n-3);
  }
  return [g,gp];
}
function hterm(d,b,z){
  return (1-d*d)/2*Math.exp(-(1-b)*z)*(1+Math.exp(-2*b*z))
    /(Math.expm1(-(1-d)*z)*Math.expm1(-(1+d)*z));
}
function finiteContact(d){
  const u=d*d,m=(1+u)/6;
  if(u<=uT)return [upperRoot(u),0];
  if(u>=.2)return [1,Infinity];
  function at(z){
    const val=q=>z<=1.5 ? seriesContact(u,q,z*z)[0]
      : localWait(u,q)-(hterm(d,Math.sqrt(q),z)-1/z**2);
    if(val(1)>=0)return [1,-1];
    const q=bisect(val,m,1),b=Math.sqrt(q);
    if(z<=1.5)return [q,seriesContact(u,q,z*z)[1]];
    const t=Math.exp(-2*b*z);
    const ld=-(1-b)-2*b*t/(1+t)-(1-d)/Math.expm1((1-d)*z)
                                    -(1+d)/Math.expm1((1+d)*z);
    return [q,-(hterm(d,b,z)*ld+2/z**3)];
  }
  let hi=2;while(at(hi)[1]<=0){hi*=2;if(hi>1e7)throw Error("unresolved endpoint");}
  const z=bisect(x=>at(x)[1],0,hi);return [at(z)[0],z*z];
}

function nearWall(d,epsilon){
  const b=1-epsilon;
  const z0=bisect(z=>slope(d,d,z,0),1,10);
  const cs=(1-d*d)/2, aInf=cs*ratio(d,d,z0,0), v=Math.cosh(d*z0)/Math.cosh(z0);
  const zPred=(2/(aInf*epsilon))**(1/3);
  const shift=3/(v*zPred*zPred);
  function pair(a){
    return [[.74*z0,1.45*z0],[.75*zPred,1.4*zPred]].map(([l,h])=>{
      const z=bisect(t=>slope(d,b,t,a),l,h);return [z*z,ratio(d,b,z,a)];
    });
  }
  const a=bisect(a=>{const w=pair(a);return w[1][1]-w[0][1]},aInf-1.8*shift,aInf);
  const w=pair(a);return {epsilon,aInf,a,slow:w[0][0],fast:w[1][0],
    fastScaled:w[1][0]/(zPred*zPred),waitShiftScaled:(aInf-a)/shift};
}

function latticeRatio(N,d,b,s,a){
  const i=Math.round((1+d)*N/2), j=Math.round((1-b)*N/2);
  if(Math.abs((1-b)*N/2-j)>1e-7||j<=0)throw Error("reset site not on grid");
  const jump=(N/2)**2, diag=2*jump+s;
  const up=new Float64Array(N-1), y=new Float64Array(N-1);
  up[0]=-jump/diag; y[0]=1/diag;
  for(let k=1;k<N-1;k++){const pivot=diag+jump*up[k-1];
    up[k]=-jump/pivot; y[k]=(1+jump*y[k-1])/pivot;}
  for(let k=N-3;k>=0;k--)y[k]-=up[k]*y[k+1];
  return 2*y[i-1]*(1+a*s)/((1-d*d)*(1-s*y[j-1]));
}

// Rigorous sign and value enclosures. Each pair stores two multiples of 10^-42.
const S = 10n ** 42n;
function floorDiv(n,d) { return n>=0n ? n/d : -((-n+d-1n)/d); }
function ceilDiv(n,d) { return -floorDiv(-n,d); }
function point(t) {
  let [w,f=""]=String(t).split(".");
  if (f.length>42 || w.startsWith("-")) throw Error("nonnegative decimal required");
  const k=BigInt(w)*S+BigInt(f.padEnd(42,"0")); return [k,k];
}
const one=point(1), two=point(2);
function add(x,y){return [x[0]+y[0],x[1]+y[1]]}
function sub(x,y){return [x[0]-y[1],x[1]-y[0]]}
function mul(x,y){
  const p=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]];
  const lo=p.reduce((a,b)=>a<b?a:b), hi=p.reduce((a,b)=>a>b?a:b);
  return [floorDiv(lo,S),ceilDiv(hi,S)];
}
function inv(x){
  if(x[0]<=0n)throw Error("positive denominator required");
  return [floorDiv(S*S,x[1]),ceilDiv(S*S,x[0])];
}
function div(x,y){return mul(x,inv(y))}
function expMinus(x){
  let v=x, k=0;
  while(v[1]>S){v=div(v,two);k++}
  let t=one, sum=one;
  for(let j=1;j<=34;j++){t=div(mul(t,v),point(j));sum=add(sum,t)}
  const next=div(mul(t,v),point(35));  // ratio in the tail <= 1/36
  let value=inv([sum[0],sum[1]+2n*next[1]]);
  while(k-->0)value=mul(value,value);
  return value;
}
function logDerivative(d,b,z,a) {
  let p=sub(one,b);
  for(const v of [sub(one,d),add(one,d)]){
    const t=expMinus(mul(v,z));
    p=add(p,div(mul(v,t),sub(one,t)));
  }
  const v=mul(two,b), t=expMinus(mul(v,z));
  p=add(p,div(mul(v,t),add(one,t)));
  return sub(p,div(two,mul(z,add(one,mul(a,mul(z,z))))));
}
function mean(d,b,z,a) {
  const c=div(sub(one,mul(d,d)),two);
  const left=sub(one,expMinus(mul(sub(one,d),z)));
  const right=sub(one,expMinus(mul(add(one,d),z)));
  const denom=mul(c,mul(expMinus(mul(sub(one,b),z)),
                    add(one,expMinus(mul(mul(two,b),z)))));
  return div(mul(add(a,inv(mul(z,z))),mul(left,right)),denom);
}
function check(x,msg){if(!x)throw Error(msg)}
function asNumbers(x){return x.map(v=>Number(v)/Number(S))}
function decimalString(value) {
  const magnitude = value < 0n ? -value : value;
  const whole = magnitude / S;
  const fraction = (magnitude % S).toString().padStart(42, "0").replace(/0+$/, "");
  return (value < 0n ? "-" : "") + whole.toString() + (fraction ? "." + fraction : "");
}
function compareWells(al,ah,intervals) {
  const d=point(".6"), b=point(".9999"), waits=[al[0],ah[1]];
  const bounds=intervals.map(pair=>{
    const [l,h]=pair.map(point), interval=[l[0],h[1]];
    // The log derivative is strictly increasing in a at every fixed z.
    check(logDerivative(d,b,l,ah)[1]<0n,"left endpoint");
    check(logDerivative(d,b,h,al)[0]>0n,"right endpoint");
    const p=logDerivative(d,b,interval,waits);
    const m=(-p[0]>p[1]?-p[0]:p[1]); // uniform bound on abs(log derivative)
    const radius=div(sub(h,l),two), mid=div(add(h,l),two);
    return [al,ah].map(a=>{
      const value=mean(d,b,mid,a);
      // Integrating the log derivative gives exp(-m*radius) >= 1-m*radius.
      return [mul(value,sub(one,mul([m,m],radius)))[0],value[1]];
    });
  });
  check(bounds[1][0][1]<bounds[0][0][0],"fast well wins at lower wait");
  check(bounds[0][1][1]<bounds[1][1][0],"slow well wins at upper wait");
  return {slowWell:bounds[0].map(asNumbers),fastWell:bounds[1].map(asNumbers),
    exactSlowWell:bounds[0].map(pair=>pair.map(decimalString)),
    exactFastWell:bounds[1].map(pair=>pair.map(decimalString))};
}
function verifyStrip(l,h,test,depth=0) {
  if(test([l,h])) return 1;
  if(depth>=32)throw Error("interval subdivision failed");
  const mid=(l+h)/2n;
  return verifyStrip(l,mid,test,depth+1)+verifyStrip(mid,h,test,depth+1);
}
function certificate() {
  const d=point(".6"),b=point(".9999"),al=point(".237"),ah=point(".238");
  const broad=compareWells(al,ah,[["3.93","3.99"],["43.74","43.86"]]);
  const lower=".237406567249",upper=".237406567252";
  const tightZ=[["3.962458555","3.962458559"],["43.804031642","43.804031648"]];
  const tight=compareWells(point(lower),point(upper),tightZ);
  const rates=[["15.70107779","15.70107784"],["1918.7931880","1918.7931887"]];
  for (let i=0;i<tightZ.length;i++) {
    const [lo,hi]=tightZ[i].map(point);
    check(point(rates[i][0])[1]<mul(lo,lo)[0] && mul(hi,hi)[1]<point(rates[i][1])[0],
          "rate enclosure");
  }
  const positive=z=>logDerivative(d,b,z,al)[0]>0n;
  const negative=z=>logDerivative(d,b,z,ah)[1]<0n;
  const highValue=z=>mean(d,b,z,al)[0]>point(".749")[1];
  const strips=[[".5","3.93",negative],["3.99","7.5",positive],
    ["7.5","11.5",highValue],["11.5","43.74",negative],["43.86","50",positive]];
  const boxes=strips.map(([l,h,test])=>verifyStrip(point(l)[0],point(h)[0],test));
  const outerLo=point(".235"),outerHi=point(".239");
  const outer=compareWells(outerLo,outerHi,[["3.88","4.07"],["43.65","44.02"]]);
  // The slow midpoint is a trial value below 0.751 throughout this wider range.
  check(mean(d,b,point("3.975"),outerHi)[1]<point(".751")[0],"slow trial");
  const outerStrips=[[".5","3.88",z=>logDerivative(d,b,z,outerHi)[1]<0n],
    ["4.07","8.5",z=>logDerivative(d,b,z,outerLo)[0]>0n],
    ["8.5","10",z=>mean(d,b,z,outerLo)[0]>point(".751")[1]],
    ["10","43.65",z=>logDerivative(d,b,z,outerHi)[1]<0n],
    ["44.02","50",z=>logDerivative(d,b,z,outerLo)[0]>0n]];
  const outerBoxes=outerStrips.map(([l,h,test])=>verifyStrip(point(l)[0],point(h)[0],test));
  // For z<=0.5, R >= 1/cosh(0.5) >= 7/8. For z>=50, the constant
  // 1-b in the log derivative exceeds its only negative term in magnitude.
  const z50=point(50), tail=sub(sub(one,b),div(two,mul(z50,add(one,mul(outerLo,mul(z50,z50))))));
  check(tail[0]>0n,"increasing tail");
  const fixed=mean(point(".4"),point(".999"),point(16),point(".405"));
  check(fixed[0]>point(".989")[1]&&fixed[1]<point(".990")[0],"finite-rate witness");
  return {...broad,coexistenceWait:[lower,upper],coexistenceRates:rates,tightBounds:tight,
    strips:boxes,outerStrips:outerBoxes,outerEndpoints:outer,
    finiteRateWitness:asNumbers(fixed),exactFiniteRateWitness:fixed.map(decimalString)};
}


const transition=doublePoint();
const contacts=[.32523,.33,.35,.38,.4,.42,.44,.445,.447,.4472].map(d=>{
  const [q,s]=finiteContact(d);return {d,b:Math.sqrt(q),s,a:localWait(d*d,q)};
});
const lattice=[20000,40000].map(N=>({N,atTie:[transition.low,transition.high]
  .map(w=>latticeRatio(N,transition.d,transition.b,w[1],transition.a)),
  fastMinusSlow:[.237,.238].map(a=>{
    const w=wells(transition.d,transition.b,a);
    return latticeRatio(N,transition.d,transition.b,w[1][1],a)
         - latticeRatio(N,transition.d,transition.b,w[0][1],a);
  })}));
const nearWallChecks=[1e-4,1e-6,1e-8].map(e=>nearWall(.6,e));
const lowerEnd=[1e-3,1e-4,1e-5].map(du=>{
  const u=uT+du, q=upperRoot(u), A3=coeff(u,q,3), qt=upperRoot(uT);
  const [qc,s]=finiteContact(Math.sqrt(u)), d4=coeff(uT,qt,4);
  return [du,s/(-28*A3/d4),(q-qc)/(7*A3*A3/(15*(2*qt-1-uT)*d4))];
});
const certificateBounds=certificate();
const comparison=[.237,transition.a,.238].map(a=>{
  const [low,high]=wells(transition.d,transition.b,a);
  return {a,slowRate:low[1],fastRate:high[1],slowMean:low[2],fastMean:high[2],
          fastMinusSlow:high[2]-low[2]};
});
check(transition.low[1]<16&&transition.high[1]>1900,"coexistence rates");
check(lattice.every(x=>x.fastMinusSlow[0]<0&&x.fastMinusSlow[1]>0),"lattice signs");
check(Math.abs(contacts[4].s-136.484674)<1e-5,"finite contact");
check(Math.abs(nearWallChecks.at(-1).fastScaled-1)<.001,"near-wall scaling");
console.log(JSON.stringify({higherPoint:{d:Math.sqrt(uT),q:upperRoot(uT),
  a:localWait(uT,upperRoot(uT)),D4:coeff(uT,upperRoot(uT),4)},transition,
  certificateBounds,comparison,contacts,lowerEnd,nearWallChecks,lattice},null,2));
