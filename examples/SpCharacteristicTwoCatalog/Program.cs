using Chevie;
using System.Numerics;

var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
Console.WriteLine(selector.GroupOrder.Evaluate(2));
Console.WriteLine(selector.ClassCount(2));
var epsilonZero = selector.ClassCatalog.ClassInfo([], new(2, "(22)"));
Console.WriteLine(string.Join(",", epsilonZero.SelfDual!.EpsilonZeroParts));
var first = selector.ClassCatalog.ClassInfo([], new(2, "4(11)"));
var second = selector.ClassCatalog.ClassInfo([], new(2, "4(2)"));
Console.WriteLine(first.CentralizerOrder.Evaluate(4));
Console.WriteLine(first.TypeName != second.TypeName && first.ClassSize == second.ClassSize);
var q = BigInteger.Pow(2, 100);
Console.WriteLine(selector.CharacterCount(q) == q * q + 2 * q + 3);
// 720
// 11
// 2
// 32
// True
// True
