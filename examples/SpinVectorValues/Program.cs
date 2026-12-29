using Chevie;

var spin = OrdinaryCharacterSelector.Spin(3, qMod8: 1);
var row = spin.Page(3, 1).Items.Single();             // U1[1|]
var column = spin.Classes.Page(6, 1).Items.Single();  // U1[1|], positive lift
var e = spin.Expression(row.Id, column.Id);
var point = e.Representative(9, character: [1], classCoordinates: [2]);
var value = spin.Specialize(point);
var z = Cyclotomic.RootOfUnity(5);
Console.WriteLine($"{value.Degree} {e.Terms.Count}"); // 8 2
Console.WriteLine(value.Value == -(z + z.Pow(4)));   // True
