using Chevie;

var pso = OrdinaryCharacterSelector.PSOEven(2, wittSign: -1, qMod4: 1);
var row = pso.Characters().Items.Single(r =>
    r.Degree == LaurentPolynomial.Variable.Pow(2) && r.Lift.Extension == GSOExtension.Marked);
var column = pso.ClassCatalog(MultiplierSquareClass.Nonsquare)
    .ClassTypes.Single(c => c.Class.FusedOrientations);
var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16) };
var point = pso.Representative(row.Id, column.Id, 9, turns, []);
var value = pso.Specialize(point);
Console.WriteLine(string.Join(", ", column.Lifts.Select(f => f.Class.Orientation))); // Even, Odd
Console.WriteLine(value.Degree); // 81
Console.WriteLine(value.Value); // -1

// The scalar stabilizer acts differently on the full and proper frames.
Console.WriteLine(column.Class.FullScalarOrder); // 2
Console.WriteLine(column.Class.ScalarOrder); // 1
var gso = OrdinaryCharacterSelector.GSOEven(2, wittSign: -1, qMod4: 1);
var other = gso.Representative(row.Lift.Id, column.Lifts[1].Id, 9, turns, point.Lift.Exponents);
Console.WriteLine(pso.SpecializeLift(other).Value == value.Value); // True
var page = pso.ExpressionPage(row.Id, column.Id, limit: 1);
Console.WriteLine(page.Terms.Items.Count); // 1
var reopened = new PSOCharacterCatalog(4, wittSign: -1, qMod4: 1);
Console.WriteLine(reopened.Specialize(point).Value == value.Value); // True
