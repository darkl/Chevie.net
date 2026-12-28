using Chevie;

var selector = OrdinaryCharacterSelector.GSp(2, qMod4: 1);
var row = selector.Characters(limit: 100).Items.Single(r =>
    r.NegativeSymbol?.Rank == 2 && r.NegativeIsDegenerate);
var column = selector.Classes(limit: 100).Items.Single(c =>
    c.Class.SelfDual is [{ Root: GSpRoot.Exchanged, UnipotentLabel: "11" }] && c.Orbits.Count == 0);
var page = selector.ExpressionPage(row.Id, column.Id, limit: 1);
Console.WriteLine($"{page.Terms.Items.Count} term; next {page.Terms.NextOffset}");

var point = selector.Representative(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["rho"] = new(1, 16) }, [0]);
var reopened = OrdinaryCharacterSelector.GSp(2, qMod4: 1);
var value = reopened.Specialize(point);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Value);
Console.WriteLine(reopened.Specialize(row.Id, column.Id, 9, point.Eigenvalues, [4]).Value);
// 1 term; next 1
// 738
// -82
// 82
