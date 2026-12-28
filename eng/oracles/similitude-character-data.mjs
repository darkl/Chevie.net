// Small formal dual marks shared by GO/GSO oracle generators; no field coordinates (MIT).
export function reciprocalStarts(api,slots,q) {
  const rational=(n,d)=>new api.Rational(n,d);
  const mod=x=>rational((x.numerator%x.denominator+x.denominator)%x.denominator,x.denominator);
  const used=new Set(),digits=[];
  for(const slot of slots) {
    const modulus=q**BigInt(slot.degree)-BigInt(slot.sign);let found;
    for(let k=1n;k<modulus&&k<128n;k++) {
      const orbit=[];
      for(let j=0;j<slot.degree;j++) {
        const x=mod(rational(k*q**BigInt(j),modulus));orbit.push(String(x),String(mod(x.neg())));
      }
      if(new Set(orbit).size!==2*slot.degree||orbit.some(x=>used.has(x)))continue;
      found=k;for(const x of orbit)used.add(x);break;
    }
    if(found===undefined)return;
    digits.push(found);
  }
  return digits;
}
