// Import of a small, stated subset of Modelica into nimblecas.simulation models.
// @author Olumuyiwa Oluwasanmi
//
// Accepted, and nothing else:
//   connector Name  ... end Name;   with exactly one `Real` and one `flow Real` member
//   model Name  declarations  [equation  equations]  end Name;
// declarations:
//   parameter Real p = expression;            constant Real c = expression;
//   Real x;    Real x(start = expression, fixed = true or false, unit = "text");
//   input Real u;    output Real y;          in models used as components
//   ConnectorName a, b;                      in models used as components
//   ModelName m(p = expression, ...);        in the imported model; the used model has no
//                                            components of its own
// equations:
//   expression = expression;                 connect(a.b, c.d);  (imported model only)
// expressions: numbers, names declared in the same model, time, + - * / ^ (not chained), unary
// minus, parentheses, der(name), and sin cos tan asin acos atan sinh cosh tanh exp log sqrt abs.
// Comments, description strings and annotation(...) are skipped. A unit is kept by nobody.
// Parameter values, modifications and start values are numbers computed from the parameters and
// constants declared before. Everything else of the language — among it if, when, for, algorithm,
// initial equation, functions, packages, inheritance, arrays, other types, dotted names outside
// connect, and names of the standard library — is refused with its line.

export module nimblecas.modelica;

import std;
import nimblecas.core;
import nimblecas.simulation;

export namespace nimblecas::sim {

// The model called `name`, or the last model in the source when name is empty. Its own variables
// are in a component named after it, each used model in a component named after the instance.
// Pins that nothing connects carry no flow, as in Modelica; an input that nothing connects is an
// error of the simulation. not_implemented for anything outside the subset, including expressions nested
// more than 200 deep or products of more than 200 factors; domain_error for
// text that is wrong in it; the message starts with "line N:".
[[nodiscard]] auto import_modelica(std::string_view source, std::string_view name = "")
    -> Checked<Model>;

}  // namespace nimblecas::sim
