// Import of a small, stated subset of Modelica into nimblecas.simulation models.
// @author Olumuyiwa Oluwasanmi
//
// Accepted, and nothing else:
//   connector Name  ... end Name;   with exactly one `Real` and one `flow Real` member
//   record Name  Real declarations  end Name;
//   function Name  input Real a; output Real y; [protected Real t;] algorithm y := expression;
//     ... end Name;                 one output; only assignments to it and to protected names
//   model Name  declarations  [equation  equations]  end Name;
// Records, functions and component models are defined before they are used.
// declarations:
//   parameter Real p = expression;            constant Real c = expression;
//   parameter Real p[n] = {e1, ..., en};
//   Real x;    Real x(start = expression, fixed = true or false, unit = "text");
//   Real x[n](each start = expression, each fixed = true or false);   or start = {e1, ..., en}
//   RecordName r, s;                          without modifications
//   input Real u;    output Real y;          in models used as components
//   ConnectorName a, b;                      in models used as components
//   ModelName m(p = expression, ...);        in the imported model; the used model has no
//                                            components of its own
// equations:
//   expression = expression;                 connect(a.b, c.d);  (imported model only)
//   for i in low:high loop equations end for;   up to four deep, a range that is not empty
// expressions: numbers, names declared in the same model, x[k] and r.a, time, + - * / ^ (not
// chained), unary minus, parentheses, der(name), sin cos tan asin acos atan sinh cosh tanh exp
// log sqrt abs, and calls of the functions above.
// A size and a subscript are whole numbers from numbers, parameters, constants and loop
// variables, at most 100. Values and sizes are computed when the source is read, so a
// modification of a parameter that the used model computes other values or sizes from is refused. Comments, description strings and annotation(...) are
// skipped. A unit is kept by nobody. Parameter values, modifications and start values are numbers
// computed from the parameters and constants declared before. Everything else of the language,
// among it if, when, algorithm in a model, initial equation, packages, inheritance, arrays of
// more than one dimension or of components, other types, dotted names outside connect, and names
// of the standard library, is refused with its line.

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
