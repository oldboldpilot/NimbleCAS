// A small LaTeX subset, what the engine writes, as native MathML.
// @author Olumuyiwa Oluwasanmi

export function escapeHTML(s) {
  return String(s).replace(/[&<>"']/g, c => (
    { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
}

const GREEK = {
  alpha:'α', beta:'β', gamma:'γ', delta:'δ', epsilon:'ε', varepsilon:'ε', zeta:'ζ',
  eta:'η', theta:'θ', vartheta:'ϑ', iota:'ι', kappa:'κ', lambda:'λ', mu:'μ', nu:'ν',
  xi:'ξ', pi:'π', rho:'ρ', sigma:'σ', tau:'τ', upsilon:'υ', phi:'φ', varphi:'φ',
  chi:'χ', psi:'ψ', omega:'ω', Gamma:'Γ', Delta:'Δ', Theta:'Θ', Lambda:'Λ', Xi:'Ξ',
  Pi:'Π', Sigma:'Σ', Phi:'Φ', Psi:'Ψ', Omega:'Ω',
};
const OPS = {
  cdot:'⋅', times:'×', div:'÷', pm:'±', mp:'∓', le:'≤', leq:'≤', ge:'≥', geq:'≥',
  neq:'≠', ne:'≠', approx:'≈', equiv:'≡', int:'∫', sum:'∑', prod:'∏', infty:'∞',
  partial:'∂', nabla:'∇', rightarrow:'→', to:'→', leftarrow:'←', Rightarrow:'⇒',
  leftrightarrow:'↔', in:'∈', notin:'∉', subset:'⊂', subseteq:'⊆', cup:'∪', cap:'∩',
  forall:'∀', exists:'∃', langle:'⟨', rangle:'⟩', ldots:'…', dots:'…', cdots:'⋯',
  mapsto:'↦', propto:'∝', sim:'∼', star:'⋆', ast:'∗', circ:'∘',
};
const FUNCS = ['arcsin','arccos','arctan','sin','cos','tan','cot','sec','csc','sinh','cosh','tanh','log','ln',
  'exp','det','dim','ker','deg','gcd','lim','max','min','arg','sup','inf'];

function tokenizeLatex(src) {
  const toks = []; let i = 0;
  while (i < src.length) {
    const c = src[i];
    if (c === '\\') {
      let j = i + 1, name = '';
      if (/[a-zA-Z]/.test(src[j])) { while (j < src.length && /[a-zA-Z]/.test(src[j])) name += src[j++]; }
      else { name = src[j]; j++; }
      if (name === 'operatorname' && src[j] === '{') {  // the name is text: bessel_j has no index
        const end = src.indexOf('}', j);
        toks.push({ t: 'ident', v: src.slice(j + 1, end) }); i = end + 1;
        continue;
      }
      toks.push({ t: 'cmd', v: name }); i = j;
    } else if (/\s/.test(c)) i++;
    else if (c === '{' || c === '}' || c === '^' || c === '_') { toks.push({ t: c }); i++; }
    else if (/[0-9.]/.test(c)) { let n = ''; while (i < src.length && /[0-9.]/.test(src[i])) n += src[i++]; toks.push({ t: 'num', v: n }); }
    else if (/[a-zA-Z]/.test(c)) { toks.push({ t: 'ident', v: c }); i++; }
    else { toks.push({ t: 'op', v: c }); i++; }
  }
  return toks;
}
function parseSeq(toks, i, stop) {
  let out = '';
  while (i < toks.length && !(stop && toks[i].t === stop)) {
    let atom = parseAtom(toks, i); i = atom.i;
    let node = atom.node, sub = null, sup = null;
    while (i < toks.length && (toks[i].t === '^' || toks[i].t === '_')) {
      const kind = toks[i].t; i++;
      const s = parseAtom(toks, i); i = s.i;
      if (kind === '^') sup = s.node; else sub = s.node;
    }
    if (sub && sup) node = `<msubsup>${node}${sub}${sup}</msubsup>`;
    else if (sub) node = `<msub>${node}${sub}</msub>`;
    else if (sup) node = `<msup>${node}${sup}</msup>`;
    out += node;
  }
  return { node: out, i };
}
function parseAtom(toks, i) {
  const tk = toks[i];
  if (!tk) return { node: '<mi></mi>', i };
  if (tk.t === '{') {
    const g = parseSeq(toks, i + 1, '}');
    let j = g.i; if (toks[j] && toks[j].t === '}') j++;
    return { node: `<mrow>${g.node}</mrow>`, i: j };
  }
  if (tk.t === 'num') return { node: `<mn>${escapeHTML(tk.v)}</mn>`, i: i + 1 };
  if (tk.t === 'ident') return { node: `<mi>${escapeHTML(tk.v)}</mi>`, i: i + 1 };
  if (tk.t === 'op') return { node: `<mo>${escapeHTML(tk.v)}</mo>`, i: i + 1 };
  if (tk.t === '^' || tk.t === '_') return { node: '<mi></mi>', i };
  if (tk.t === 'cmd') {
    const name = tk.v;
    if (name === 'frac') { const a = parseAtom(toks, i + 1); const b = parseAtom(toks, a.i); return { node: `<mfrac>${a.node}${b.node}</mfrac>`, i: b.i }; }
    if (name === 'sqrt') { const a = parseAtom(toks, i + 1); return { node: `<msqrt>${a.node}</msqrt>`, i: a.i }; }
    if (name === 'left' || name === 'right') {
      const d = toks[i + 1];
      if (d && (d.t === 'op' || d.t === 'cmd')) { const sym = d.t === 'op' ? d.v : (OPS[d.v] || ''); return { node: `<mo>${escapeHTML(sym)}</mo>`, i: i + 2 }; }
      return { node: '', i: i + 1 };
    }
    if (Object.prototype.hasOwnProperty.call(GREEK, name)) return { node: `<mi>${GREEK[name]}</mi>`, i: i + 1 };
    if (Object.prototype.hasOwnProperty.call(OPS, name)) return { node: `<mo>${OPS[name]}</mo>`, i: i + 1 };
    if (FUNCS.indexOf(name) !== -1) return { node: `<mi>${name}</mi>`, i: i + 1 };
    if (name === '{' || name === '}' || name === ',' || name === ';' || name === ' ') return { node: `<mo>${escapeHTML(name.trim())}</mo>`, i: i + 1 };
    throw new Error('unsupported LaTeX command: \\' + name);
  }
  return { node: '<mi></mi>', i: i + 1 };
}
export function latexToMathML(latex) {
  const seq = parseSeq(tokenizeLatex(latex), 0, null);
  return `<math xmlns="http://www.w3.org/1998/Math/MathML" display="block"><mrow>${seq.node}</mrow></math>`;
}
