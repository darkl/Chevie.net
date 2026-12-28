using Chevie;

var catalog = OrdinaryCharacterSelector.GSp(2, qMod4: 1);
var fork = catalog.Characters(limit: 100).Items.Single(row =>
    row.NegativeSymbol?.Rank == 2 && row.NegativeIsDegenerate);
var classes = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare);
var label = classes.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Exchanged, 1, "11"));
var expression = catalog.Expression(fork.Id, label);
var point = new Dictionary<string, Rational> {
    ["mu"] = new(1, 8), ["rho"] = new(1, 16)
};
Console.WriteLine(expression.Degree.Evaluate(9));
Console.WriteLine(expression.Specialize(9, point, [0]).Value);
Console.WriteLine(expression.Specialize(9, point, [4]).Value);
// 738
// 82
// -82
