using Chevie;

var group = OrdinaryCharacterSelector.OOdd(1, qMod4: 3);
var determinant = group.Characters().Items.Single(r =>
    r.CentralSign == -1 && r.NegativeSymbol is null && r.Degree == LaurentPolynomial.One);
var lifts = group.Classes().Items.Where(c => c.Orthogonal.Label == "+ 11").ToArray();
var roots = new Dictionary<string, Rational>();
foreach (var c in lifts)
    Console.WriteLine(group.Specialize(determinant.Id, c.Id, 3, roots, []).Value);

// The degree-three SO row with central sign +1 descends on either lift.
var row = group.Characters().Items.Single(r =>
    r.CentralSign == 1 && r.Orthogonal.Label == "(0,1 | 1)");
var image = OrdinaryCharacterSelector.POImageOdd(1, 3);
var proper = OrdinaryCharacterSelector.PSOImageOdd(1, 3);
foreach (var c in lifts)
{
    var point = group.Representative(row.Id, c.Id, 3, roots, []);
    var trace = image.SpecializeLift(point).Value;
    Console.WriteLine(trace); // 3
    Console.WriteLine(trace == proper.SpecializeLift(point).Value); // True
}

// Replay a marked projective class with its own selector identity.
var projected = image.Characters().Items.Single(r => r.Orthogonal.Id == row.Orthogonal.Id);
var identity = image.Classes().Items.Single(c => c.Orthogonal.Id == lifts[0].Orthogonal.Id);
var mark = image.Representative(projected.Id, identity.Id, 3, roots, []);
var reopened = OrdinaryCharacterSelector.POImageOdd(1, 3);
var page = reopened.ExpressionPage(projected.Id, identity.Id, limit: 1);
Console.WriteLine(page.Terms.Items.Single().Coefficient); // q
Console.WriteLine(reopened.Specialize(mark).Value); // 3
