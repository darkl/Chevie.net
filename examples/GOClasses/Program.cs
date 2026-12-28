using Chevie;

foreach (var witt in new[] { 1, -1 })
{
    var square = new GOClassCatalog(4, witt, MultiplierSquareClass.Square, qMod4: 1, determinantSign: -1);
    var nonsquare = new GOClassCatalog(4, witt, MultiplierSquareClass.Nonsquare, qMod4: 1, determinantSign: -1);
    Console.WriteLine(square.ClassCount(9));
    Console.WriteLine(nonsquare.ClassCount(9));
}
// 11
// 9
// 11
// 9

// Both odd-space discriminants travel together under the common similitude.
var catalog = new GOClassCatalog(4, determinantSign: -1);
var line = new SOOddBlock(0, "1");
var traceZero = catalog.ClassInfo([new(1, 1, 1)], line, line, scalarOrder: 2);
traceZero.ValidateRepresentative(9, new Dictionary<string, Rational> {
    ["mu"] = 0, ["c"] = 0, ["x1"] = new(1, 4)
});
Console.WriteLine(string.Join("; ", traceZero.RationalMarks.Cast<GOClassMark.SquareOuter>()
    .Select(m => $"{m.PositiveDiscriminantSign},{m.NegativeDiscriminantSign}")));
Console.WriteLine(traceZero.CentralizerOrder.Evaluate(9));
Console.WriteLine(traceZero.ClassSize.Evaluate(9));
var family = catalog.ClassTypes.Single(f => f.Class.TypeName == traceZero.TypeName);
Console.WriteLine(new GOClassCatalog(4, determinantSign: -1).Class(family.Id).Id == family.Id);
// 1,1; -1,-1
// 128
// 64800
// True

// An odd return over the quadratic field is a different determinant component.
var returned = new GOClassCatalog(6, -1, MultiplierSquareClass.Nonsquare);
var regular = returned.ClassInfo([], new SOOddBlock(1, "2"), scalarOrder: 2);
regular.ValidateRepresentative(9, new Dictionary<string, Rational> {
    ["mu"] = new(1, 8), ["c"] = new(1, 16)
});
Console.WriteLine(regular.DeterminantSign);
Console.WriteLine(regular.CentralizerOrder.Evaluate(9));
Console.WriteLine(regular.Multiplicity(9));
// -1
// 1296
// 1
