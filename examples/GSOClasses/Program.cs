using Chevie;

// Fixed-multiplier counts retain both vector Witt forms and both square classes.
foreach (var form in new[] { 1, -1 })
    foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
    {
        var catalog = new GSOClassCatalog(4, form, branch, qMod4: 1);
        Console.WriteLine(catalog.ClassCount(9));
    }
// 102
// 100
// 84
// 82

var split = new GSOClassCatalog(4, 1, MultiplierSquareClass.Square, qMod4: 3);
var axes = split.ClassTypes.Where(f => f.Class.Positive?.Labels.Count == 2).ToArray();
Console.WriteLine(string.Join(" / ", axes.Select(f => f.Class.Positive!.UnipotentLabel)));
// 11,2 / 2,11

var nonsplit = new GSOClassCatalog(4, -1, MultiplierSquareClass.Nonsquare, qMod4: 1);
var returned = nonsplit.ClassInfo([], new SOEvenBlock(1, -1, "11"), fullScalarOrder: 2);
returned.ValidateRepresentative(9, new Dictionary<string, Rational>
{
    ["mu"] = new(1, 8),
    ["c"] = new(1, 16)
});
Console.WriteLine(returned.FullScalarOrder);
Console.WriteLine(returned.ScalarOrder);
Console.WriteLine(returned.CentralizerOrder.Evaluate(9));
// 2
// 1
// 1312

var family = nonsplit.Classes(limit: 1).Items.Single();
Console.WriteLine(new GSOClassCatalog(4, -1, MultiplierSquareClass.Nonsquare, 1)
    .Class(family.Id).Class.TypeName == family.Class.TypeName);
// True
