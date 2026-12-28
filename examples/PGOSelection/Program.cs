using Chevie;

var pgo = OrdinaryCharacterSelector.PGOEven(2, wittSign: -1, qMod4: 1);
var row = pgo.Characters(limit: 100).Items.Single(r =>
    r.Lift.Orthogonal.Positive?.Rank == 1 && r.Lift.Extension == GOExtension.Positive &&
    r.Lift.Connected.Extension == GSOExtension.Marked &&
    r.Orbits is [{ Sign: -1, Degree: 1 }] && r.QuadraticSigns[0] == 1);
var column = pgo.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1)
    .ClassTypes.Single(c => c.Class.ScalarOrder == 1 && c.Class.Lift.Primary is [{ Sign: -1 }]);
var turns = new Dictionary<string, Rational> {
    ["mu"] = new(1, 8), ["c"] = new(1, 16), ["x1"] = new(1, 80) };
var point = pgo.Representative(row.Id, column.Id, 9, turns, [2]);
var exact = pgo.Specialize(point);
var z = Cyclotomic.RootOfUnity(10);
Console.WriteLine(exact.Degree); // 82
Console.WriteLine(point.MultiplierExponent); // -1
Console.WriteLine(exact.Value == z + z.Conjugate()); // True

// Scaling the lift by one eighth of a turn shifts mu by two eighths.
// The nonsquare-chart eigenvalue belongs to g itself and scales with it.
var scaled = new Dictionary<string, Rational> {
    ["mu"] = new(3, 8), ["c"] = new(3, 16), ["x1"] = new(11, 80) };
Console.WriteLine(pgo.Specialize(row.Id, column.Id, 9, scaled, [2]).Value == exact.Value); // True
var first = pgo.ExpressionPage(row.Id, column.Id, limit: 1);
Console.WriteLine(first.Terms.NextOffset); // 1
turns.Clear();
var reopened = OrdinaryCharacterSelector.PGOEven(2, wittSign: -1, qMod4: 1);
Console.WriteLine(reopened.Specialize(point).Value == exact.Value); // True
Console.WriteLine(reopened.SpecializeLift(point.Lift).Value == exact.Value); // True
