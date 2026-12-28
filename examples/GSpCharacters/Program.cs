using Chevie;

var gl2 = OrdinaryCharacterSelector.GSp(1, qMod4: 3);
var first = gl2.Characters(limit: 2).Items;
gl2.ValidateParameters(first[1].Id, 7, [1, 0]);
Console.WriteLine(first[0].Degree.Evaluate(7));
Console.WriteLine(gl2.Multiplicity(first[0].Id, 7));
Console.WriteLine(first[1].MultiplierPowers[0]);

var plane = gl2.Characters().Items.Last();
Console.WriteLine(plane.TwistStabilizer);
Console.WriteLine(plane.Inputs.Single().Modulus.Evaluate(7));

var gsp4 = OrdinaryCharacterSelector.GSp(2, qMod4: 3);
var fork = gsp4.Characters(limit: 1000).Items.Single(row =>
    row.NegativeSymbol?.Rank == 2 && row.NegativeIsDegenerate);
Console.WriteLine(gsp4.CharacterCount(3));
Console.WriteLine(fork.TwistStabilizer);
Console.WriteLine(fork.Degree);
// 8
// 12
// 1
// 2
// 3
// 38
// 1
// q^3 + q
