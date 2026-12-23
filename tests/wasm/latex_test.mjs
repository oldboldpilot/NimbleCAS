// Tests of web/latex.js, under node: node tests/wasm/latex_test.mjs
// @author Olumuyiwa Oluwasanmi

import assert from 'node:assert/strict';
import test from 'node:test';

import { latexToMathML } from '../../web/latex.js';

const inside = (latex) => latexToMathML(latex).match(/<mrow>(.*)<\/mrow><\/math>$/)[1];

test('what the engine writes', () => {
  assert.equal(inside(String.raw`\frac{3 x^{2}}{2}`),
    '<mfrac><mrow><mn>3</mn><msup><mi>x</mi><mrow><mn>2</mn></mrow></msup></mrow><mrow><mn>2</mn></mrow></mfrac>');
  assert.equal(inside(String.raw`\sqrt{2}`), '<msqrt><mrow><mn>2</mn></mrow></msqrt>');
  assert.equal(inside(String.raw`\cos\left(x\right)`), '<mi>cos</mi><mo>(</mo><mi>x</mi><mo>)</mo>');
});

test('the name of a function is one identifier', () => {
  assert.equal(inside(String.raw`\operatorname{erf}\left(x\right)`), '<mi>erf</mi><mo>(</mo><mi>x</mi><mo>)</mo>');
  assert.equal(inside(String.raw`\operatorname{bessel_j}`), '<mi>bessel_j</mi>');
  assert.equal(inside(String.raw`\operatorname{a<b}`), '<mi>a&lt;b</mi>');
});

test('an unknown construct is an error, not a wrong formula', () => {
  assert.throws(() => latexToMathML(String.raw`\begin{pmatrix}1\end{pmatrix}`), /unsupported/);
});
