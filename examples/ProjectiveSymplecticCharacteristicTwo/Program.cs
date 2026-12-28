using Chevie;

foreach (var selector in new[] {
    OrdinaryCharacterSelector.PSpCharacteristicTwo(2),
    OrdinaryCharacterSelector.PGSpCharacteristicTwo(2)
})
{
    var row = selector.Characters(limit: 1000).Items.Single(r => r.Orbits.Count == 0 &&
        r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 2 }) && r.PositiveSymbol.Lower.SequenceEqual(new[] { 1 }));
    var columns = selector.Classes(limit: 1000).Items;
    var transvection = columns.Single(c => c.Class.SelfDual?.UnipotentLabel == "211");
    var adjoint = selector.Quotient == SymplecticQuotientKind.Adjoint;
    var marks = adjoint ? new Dictionary<string, Rational> { ["mu"] = new(6, 7) } : new();
    var point = selector.Representative(row.Id, transvection.Id, 8, marks, []);
    var reopened = adjoint ? OrdinaryCharacterSelector.PGSpCharacteristicTwo(2) : OrdinaryCharacterSelector.PSpCharacteristicTwo(2);
    var value = reopened.Specialize(point);
    Console.WriteLine(value.Degree);
    Console.WriteLine(value.Value);
    var split = columns.Single(c => c.Class.SelfDual == null &&
        c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
        c.Orbits.All(o => o.Partition.SequenceEqual(new[] { 1 })));
    // In the adjoint chart mu=alpha^6 and sqrt(mu)=alpha^3;
    // the original alpha^4, alpha^5 roots normalize to alpha, alpha^2.
    marks["x1"] = new(adjoint ? 4 : 1, 7);
    marks["x2"] = new(adjoint ? 5 : 2, 7);
    Console.WriteLine(selector.Specialize(row.Id, split.Id, 8, marks, []).Value);
}
// 324
// 36
// 2
// 324
// 36
// 2
