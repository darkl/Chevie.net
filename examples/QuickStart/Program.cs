using Chevie;

var half = new Rational(1, 2);
var q = LaurentPolynomial.Variable;
if (half + half != Rational.One || ((q - 1) * (q + 1)).Evaluate(3) != 8)
    throw new InvalidOperationException("Installed package arithmetic check failed.");
Console.WriteLine("Exact arithmetic: 1/2 + 1/2 = 1; (q^2 - 1)(3) = 8.");
var e3 = Cyclotomic.RootOfUnity(3);
if (e3 + e3.Conjugate() != -1 || e3 * e3.Inverse() != 1)
    throw new InvalidOperationException("Installed package cyclotomic check failed.");
Console.WriteLine("Cyclotomics: E(3) + conjugate(E(3)) = -1.");
var group = CoxeterGroup.B(3);
var element = group.FromWord(0, 1, 2);
if (group.Order != 48 || group.PositiveRootCount != 9 || group.LongestElement.Length != 9 ||
    element.Length != 3 || element * element.Inverse() != group.Identity ||
    !element.IsBruhatLessThanOrEqualTo(group.LongestElement))
    throw new InvalidOperationException("Installed package Coxeter check failed.");
Console.WriteLine($"{group.Name}: order {group.Order}, {group.PositiveRootCount} positive roots; word [0, 1, 2] has length {element.Length}.");

{
    var picker = OrdinaryCharacterSelector.GL(2);
    var selectedRow = picker.Characters(limit: 1).Items[0];
    var selectedColumn = picker.Classes(limit: 1).Items[0];
    var expression = picker.Expression(selectedRow.Id, selectedColumn.Id);
    var window = picker.ExpressionPage(selectedRow.Id, selectedColumn.Id, limit: 1);
    if (window.Terms.NextOffset != 1 || window.Terms.Items.Count != 1 ||
        selectedColumn.Label != "1:[1] | 1:[1]" || expression.Terms.Count != 2 ||
        expression.Terms[0].Arguments[0][0].Orbit != "x1" || picker.Multiplicity(selectedRow.Id, 5) != 6)
        throw new InvalidOperationException("Installed package GL selector check failed.");
    Console.WriteLine($"GL(2) principal series has {expression.Terms.Count} terms on {selectedColumn.Label}.");
}

{
    var picker = OrdinaryCharacterSelector.GU(3);
    var selectedRow = picker.Characters().Items.Single(r => r.Label == "3:[1]");
    var selectedColumn = picker.Classes().Items.Single(c => c.Label == "3:[1]");
    var point = new Dictionary<string, Rational> { ["x1"] = new Rational(1, 28) };
    var result = picker.Specialize(selectedRow.Id, selectedColumn.Id, 3, point, [1]);
    var root = Cyclotomic.RootOfUnity(28);
    if (result.Degree != 32 || result.Value != -(root + root.Pow(25) + root.Pow(9)))
        throw new InvalidOperationException("Installed package GU specialization check failed.");
    Console.WriteLine($"GU(3, 3) elliptic degree {result.Degree} with {result.Terms.Count} contributions.");
}

{
    var picker = OrdinaryCharacterSelector.GL(2);
    var firstProfile = picker.Characters(limit: 1).Items[0];
    var size = System.Numerics.BigInteger.One << 127;
    var branches = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SU, 7);
    if (picker.Multiplicity(firstProfile.Id, size) != (size - 1) * (size - 2) / 2 ||
        branches.Single(b => b.Admits(13)).FieldIndex != 14)
        throw new InvalidOperationException("Installed package field selection check failed.");
    Console.WriteLine($"SU(7) determinant indices: {string.Join(", ", branches.Select(b => b.FieldIndex))}.");
}

{
    var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PSL, 2).Single(b => b.Admits(5));
    var catalog = OrdinaryCharacterSelector.TypeA(branch);
    var splitRows = catalog.Characters().Items.Where(r => r.ScalarOrder == 2).ToArray();
    var involutions = catalog.Classes().Items.Single(c => c.Stabilizer == 2);
    var size = catalog.GroupOrder.Evaluate(5) / involutions.CentralizerOrder.Evaluate(5);
    if (!splitRows.Select(r => r.Index).SequenceEqual([0, 1]) || size != 15 ||
        splitRows.Any(r => r.Degree.Evaluate(5) != 3 || catalog.Multiplicity(r.Id, 5) != 1))
        throw new InvalidOperationException("Installed package determinant catalog check failed.");
    Console.WriteLine($"PSL(2, 5) has {splitRows.Length} degree-three constituents and {size} involutions.");
}

{
    var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PGL, 2).Single(b => b.Admits(3));
    var field = OrdinaryCharacterSelector.TypeA(branch).At(3);
    var nonlifting = field.ReduceClass([new(1, 0, 1), new(1, 1, 1)], new Rational(1, 4));
    if (nonlifting.Family.Obstruction != 1 || nonlifting.ClassSize != 6 ||
        field.Class(nonlifting.Family.Id, nonlifting.Starts).Key != nonlifting.Key ||
        !field.Characters().Select(r => r.Degree).Order().SequenceEqual([1, 1, 2, 3, 3]))
        throw new InvalidOperationException("Installed package determinant representative check failed.");
    Console.WriteLine($"PGL(2, 3) has a nonlifting class of size {nonlifting.ClassSize}.");
}

{
    var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SL, 2)
        .Single(b => b.Admits(3));
    var picker = OrdinaryCharacterSelector.TypeA(branch);
    var field = picker.At(3);
    var r = field.ReduceCharacter([new(1, 0, 1), new(1, 1, 1)], index: 0);
    var c = field.ReduceClass([new(1, 0, 2)], 0);
    var expression = picker.Expression(r.Family.Id, c.Family.Id);
    var constituentValue = expression.Specialize(r, c);
    var window = picker.ExpressionPage(r.Family.Id, c.Family.Id, offset: 1, limit: 1);
    var terms = window.Cases.Single(b => b.Admits(3)).Terms;
    if (terms.NextOffset != null || terms.Items.Single().Coefficient[1] != constituentValue.RadicalCoefficient ||
        picker.Specialize(r.Family.Id, c.Family.Id, 3, r.Starts, c.Starts) != constituentValue ||
        constituentValue.Degree != 2 || constituentValue.Constant != half ||
        constituentValue.RadicalCoefficient != Cyclotomic.RootOfUnity(4) * half ||
        constituentValue.Radicand != 3)
        throw new InvalidOperationException("Installed package determinant expression check failed.");
    Console.WriteLine("SL(2, 3) constituent 0 has value (1 + i√3)/2 at the regular unipotent origin.");
}

{
    var picker = OrdinaryCharacterSelector.Sp(1);
    var r = picker.Characters(limit: 1).Items.Single();
    var c = picker.Classes(limit: 1).Items.Single();
    var principal = picker.Specialize(r.Id, c.Id, 7, new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, [1]);
    var odd = OrdinaryCharacterSelector.SOOdd(1);
    if (principal.Degree != 8 || principal.Value.Constant != Cyclotomic.One || !principal.Value.RadicalCoefficient.IsZero ||
        picker.Multiplicity(c.Id, 7) != 2 || odd.Classes().Items.Count(f => odd.Multiplicity(f.Id, 3) > 0) != 5)
        throw new InvalidOperationException("Installed package reciprocal family check failed.");
    Console.WriteLine("Sp(2, 7) split principal series has degree 8 and value 1 at a generator of the split torus.");
}

{
    var soPicker = OrdinaryCharacterSelector.SOOdd(3);
    var r = soPicker.Characters(limit: 200).Items.Single(r => r.Label == "(0,1,2 | ) +1[1]");
    var c = soPicker.Classes(limit: 200).Items.Single(c => c.Label == "+ 1 − split 2,2(11) +1[1]");
    var f = soPicker.Expression(r.Id, c.Id);
    var atGenerator = soPicker.Specialize(r.Id, c.Id, 7,
        new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, [1]);
    if (f.Terms.Count != 2 || atGenerator.Value != 3 ||
        f.Terms.Any(t => t.Coefficient != (q - 1) * half))
        throw new InvalidOperationException("Installed package SO(7) nonuniform character check failed.");
    Console.WriteLine("SO(7, 7) nonuniform line-Levi character has value 3 on the marked mixed class.");
}

{
    var evenCatalog = new SOEvenClassCatalog(8);
    var evenBlock = new SOEvenBlock(2, 1, "11,2");
    var aligned = evenCatalog.ClassInfo([], evenBlock, evenBlock);
    var reversed = aligned.OppositeOrientation();
    var f = evenCatalog.Expression([1, 3], reversed, ["eta", "psi"]);
    var atThree = f.Specialize(3, new Dictionary<string, Rational>(), [0, 0]);
    if (aligned.ConnectedLabels.Count != 2 || aligned.ComponentStabilizerOrder != 1 ||
        reversed.Name == aligned.Name || atThree.Value != -32)
        throw new InvalidOperationException("Installed package even SO orientation check failed.");
    Console.WriteLine("SO+(8, 3) determinant transport retains the opposite very-even class and value -32.");
}

{
    var dualCatalog = new SOEvenCharacterCatalog(4);
    var pair = dualCatalog.Characters(limit: 64).Items.Where(r =>
        r.Positive is { Rank: 1, WittSign: 1 } &&
        r.Negative is { Rank: 1, WittSign: 1 }).ToArray();
    var defects = pair.Select(r => r.Expansion.Single(t => t.Defects.SequenceEqual(new[] { 2, 0 })).Coefficient).ToArray();
    if (pair.Length != 2 || pair[0].Degree.Evaluate(3) != 8 ||
        defects[0] != half || defects[1] != -half || pair.Any(r => r.ComponentGroupOrder != 2))
        throw new InvalidOperationException("Installed package even SO Fourier/Jordan check failed.");
    Console.WriteLine("SO+(4) ordered constituents retain opposite nonuniform coefficients 1/2 and -1/2.");
}

{
    var evenCatalog = new SOEvenCharacterCatalog(6);
    var pair = evenCatalog.Characters(limit: 200).Items.Where(r =>
        r.Positive is { Rank: 1, WittSign: 1 } && r.Negative is { Rank: 1, WittSign: 1 } &&
        r.Factors is [{ Degree: 1, Sign: 1 }]).ToArray();
    var evenMixed = new SOEvenJordanClass(6, 1, [new(1, 1, 1)], new(2, 1, "2,2(11)"));
    var evenPositive = evenCatalog.Expression(pair[0].Id, evenMixed);
    var evenNegative = evenCatalog.Expression(pair[1].Id, evenMixed);
    var point = new Dictionary<string, Rational> { ["x1"] = new(1, 6) };
    if (evenPositive.Terms.Count(t => t.QuadraticMinusOne) != 2 ||
        evenPositive.Specialize(7, point, [1]).Value - evenNegative.Specialize(7, point, [1]).Value != -7)
        throw new InvalidOperationException("Installed package mixed even SO ordinary check failed.");
    Console.WriteLine("SO+(6, 7) ordered constituents differ by -7 on the marked mixed class.");
}

{
    var evenPicker = OrdinaryCharacterSelector.SOEven(3, qMod4: 3);
    var selectedEvenRows = evenPicker.Characters(limit: 200).Items.Where(r =>
        r.Positive is { Rank: 1, WittSign: 1 } && r.Negative is { Rank: 1, WittSign: 1 } &&
        r.Factors is [{ Degree: 1, Sign: 1 }]).ToArray();
    var selectedEvenColumn = evenPicker.Classes(limit: 200).Items.Single(c =>
        c.Class.Positive is { Rank: 2, WittSign: 1, UnipotentLabel: "2,2(11)" } &&
        c.Class.Negative == null && c.Orbits is [{ Degree: 1, Sign: 1 }]);
    var selectedEvenPage = evenPicker.ExpressionPage(selectedEvenRows[0].Id, selectedEvenColumn.Id, limit: 1);
    var evenTurns = new Dictionary<string, Rational> { ["x1"] = new(1, 6) };
    var evenPointA = evenPicker.Representative(selectedEvenRows[0].Id, selectedEvenColumn.Id, 7, evenTurns, [1]);
    var evenPointB = evenPicker.Representative(selectedEvenRows[1].Id, selectedEvenColumn.Id, 7, evenTurns, [1]);
    if (selectedEvenPage.QMod4 != 3 || selectedEvenPage.Terms.Items.Count != 1 ||
        evenPicker.Specialize(evenPointA).Value - evenPicker.Specialize(evenPointB).Value != -7)
        throw new InvalidOperationException("Installed package even SO common selector check failed.");
    Console.WriteLine("SO+(6, 7) common selector replays marked constituents and exact term pages.");
}

var jordan = new GLJordanClass(4, new GLPrimary("b", 2, 1), new GLPrimary("a", 1, 2));
if (jordan.TypeName != "1:[2] | 2:[1]" || jordan.CentralizerOrder.Evaluate(3) != 48 ||
    jordan.ClassSize.Evaluate(3) != 505440 || jordan.ClassMultiplicity.Evaluate(3) != 6)
    throw new InvalidOperationException("Installed package GL(4) Jordan class check failed.");
Console.WriteLine($"GL(4, 3) Jordan type {jordan.TypeName} has {jordan.ClassMultiplicity.Evaluate(3)} classes of size {jordan.ClassSize.Evaluate(3)}.");

var guJordan = new GUJordanClass(4, new GUPrimary("b", 2, 1), new GUPrimary("a", 1, 2));
if (guJordan.CentralizerOrder.Evaluate(3) != 96 || guJordan.ClassSize.Evaluate(3) != 544320 ||
    guJordan.ClassMultiplicity.Evaluate(3) != 8 || !guJordan.OrbitConditions.Single().Inverted)
    throw new InvalidOperationException("Installed package GU(4) Jordan class check failed.");
Console.WriteLine($"GU(4, 3) Jordan type {guJordan.TypeName} has {guJordan.ClassMultiplicity.Evaluate(3)} classes of size {guJordan.ClassSize.Evaluate(3)}.");

var guMixed = new GUJordanClass(7, new GUPrimary("b", 2, 1, 1), new GUPrimary("a", 1, 2, 1));
var guColumn = UnipotentValues.GUOnClass(guMixed);
if (guColumn.RowNames[8] != "^2A2:1.1" || guColumn[8] != -q.Pow(3) - q || guColumn[8].Evaluate(3) != -30)
    throw new InvalidOperationException("Installed package GU(7) mixed class check failed.");
Console.WriteLine($"GU(7) character {guColumn.RowNames[8]} gives {guColumn[8]} on {guMixed.TypeName}.");

var guTorusClass = new GUJordanClass(5, new GUPrimary("x", 2, 1), new GUPrimary("y", 3, 1));
var guDl = new GUDeligneLusztigExpression(guTorusClass, [1], ["eta", "psi"]);
if (guDl.CharacterModuli[0] != q.Pow(2) - 1 || guDl.CharacterModuli[1] != q.Pow(3) + 1 ||
    guDl.Terms.Count != 6 || !guDl.Terms[4].Atoms[1].Inverted || guDl.TrivialCharacterValue != 6)
    throw new InvalidOperationException("Installed package GU(5) Deligne–Lusztig check failed.");
Console.WriteLine($"GU(5) Deligne–Lusztig sum has {guDl.Terms.Count} terms and trivial-character value {guDl.TrivialCharacterValue}.");

var guOrdinary = new GUCharacterExpression(new GUJordanClass(2, new GUPrimary("b", 2, 1)),
    [new GUCharacterFactor("eta", 2, 1)]);
if (guOrdinary.Degree != q + 1 || guOrdinary.Factors[0].Modulus != q.Pow(2) - 1 ||
    guOrdinary.Terms.Count != 2 || guOrdinary.Terms[1].Arguments[0][0] != new GUNormPower("b", 2, 2, 0, 1, -1))
    throw new InvalidOperationException("Installed package GU(2) ordinary character check failed.");
Console.WriteLine($"GU(2) principal series of degree {guOrdinary.Degree} gives eta(b) + eta(b^(-q)).");

var pgu = new PGUCharacterExpression(new GUJordanClass(2, new GUPrimary("b", 2, 1)),
    [new GUCharacterFactor("eta", 1, 2)], scalarOrder: 2);
pgu.ValidateCharacterExponents(3, [2]);
pgu.ValidateLift(3, [new Rational(1, 8)]);
pgu.ValidateLift(3, [new Rational(3, 8)]);
if (pgu.ScalarModulus != q + 1 || pgu.ScalarWeights[0] != 2 || pgu.Terms.Single().Coefficient != 1)
    throw new InvalidOperationException("Installed package PGU(2) descent check failed.");
Console.WriteLine($"PGU(2) determinant character descends with scalar modulus {pgu.ScalarModulus}.");

var su = new SUCharacterExpression(new GUJordanClass(2, new GUPrimary("x", 1, 2)),
    [new("eta", 2, 1)], labelPower: 1);
var suValue = su.IrreducibleValue(5, phases: [0], exponents: [1]);
if (su.DeterminantTwist[0] != 1 - q || su.ClassSplittingIndex(5) != 2 ||
    su.RestrictionIndex(5, [1]) != 1 || su.RestrictionIndex(5, [2]) != 2 ||
    suValue.Degree != q + 1 || suValue.Terms.Single().Coefficient != 1)
    throw new InvalidOperationException("Installed package SU(2) restriction check failed.");
Console.WriteLine($"SU(2) restriction of degree {suValue.Degree} has coefficient 1 on the regular unipotent class.");

var plane = new SUCharacterExpression(new GUJordanClass(2, new GUPrimary("x", 1, 2)),
    [new("eta", 2, 1)], labelPower: 0);
Cyclotomic PlaneValue(int index, int origin) =>
    plane.OrderedConstituent(2, index, [1, 0], origin).Specialize(9, [0], [4]).Value;
if (PlaneValue(0, 0) != -1 || PlaneValue(1, 0) != 2 || PlaneValue(0, 1) != 2 || PlaneValue(1, 1) != -1)
    throw new InvalidOperationException("Installed package ordered SU(2) character check failed.");
Console.WriteLine("Ordered SU(2, 9) values change from (-1, 2) to (2, -1) with the Hermitian cut origin.");

var psu = new SUCharacterExpression(new GUJordanClass(3, new GUPrimary("x", 1, 1), new GUPrimary("y", 2, 1)),
    [new("a", 1, 1), new("b", 2, 1)]);
var psuValue = psu.IrreduciblePSUValue(5, [new(1, 6), new(1, 24)], [2, 1]);
var psuTranslate = psu.IrreduciblePSUValue(5, [new(1, 2), new(3, 8)], [2, 1]);
if (psuValue.Degree != q.Pow(3) + 1 || psuValue.Terms.Count != 2 ||
    !psuValue.Terms.SequenceEqual(psuTranslate.Terms))
    throw new InvalidOperationException("Installed package PSU(3) descent check failed.");
Console.WriteLine($"PSU(3) character of degree {psuValue.Degree} gives the same two terms on both lifts.");

var psuMixed = new GUJordanClass(4, new GUPrimary("x", 1, 2), new GUPrimary("y", 1, 2));
GUCharacterFactor[] psuFactors = [new("a", 1, 2), new("b", 1, 2)];
var psuOriginal = new SUCharacterExpression(psuMixed, psuFactors, labelPower: 0);
var psuRebased = new SUCharacterExpression(psuMixed, psuFactors, labelPower: 1);
for (var j = 0; j < 2; j++)
{
    var a = psuOriginal.OrderedConstituent(2, j, [1, 0], originPower: 0).SpecializePSU(3, [0, half], [0, 2]);
    var moved = psuOriginal.OrderedConstituent(2, j, [1, 0], originPower: 1).SpecializePSU(3, [0, half], [0, 2]);
    var b = psuRebased.OrderedConstituent(2, j, [1, 0], originPower: 1).SpecializePSU(3, [half, 0], [0, 2]);
    if (a.Value != (j == 0 ? 3 : 0) || moved.Value != (j == 0 ? 0 : 3) ||
        a.Value != b.Value || !a.Terms.SequenceEqual(b.Terms))
        throw new InvalidOperationException("Installed package ordered PSU(4) descent check failed.");
}
Console.WriteLine("Ordered PSU(4, 3) values are (3, 0) on both marked lifts.");

var mixed = new GLJordanClass(6, new GLPrimary("b", 2, 1, 1), new GLPrimary("a", 1, 2));
var column = UnipotentValues.GLOnClass(mixed);
if (column.RowNames[3] != "222" || column[3] != q.Pow(2) + 1 || column[3].Evaluate(3) != 10)
    throw new InvalidOperationException("Installed package GL(6) mixed class check failed.");
Console.WriteLine($"GL(6, 3) character {column.RowNames[3]} has value {column[3].Evaluate(3)} on mixed type {mixed.TypeName}.");

var dl = new GLDeligneLusztigExpression(mixed, [0, 2, 4], ["chi", "psi", "eta"]);
var atom = dl.Terms[1].Atoms[1];
if (dl.Terms.Count != 12 || dl.Terms[1].Coefficient != q.Pow(2) + 1 ||
    atom != new GLTorusCharacterAtom("psi", 2, "b", 2, 1) || dl.TrivialCharacterValue != 12 * (q.Pow(2) + 1))
    throw new InvalidOperationException("Installed package GL(6) Deligne–Lusztig check failed.");
Console.WriteLine($"GL(6) Deligne–Lusztig sum has {dl.Terms.Count} terms and trivial-character value {dl.TrivialCharacterValue}.");

var ordinary = new GLCharacterExpression(
    new GLJordanClass(3, new GLPrimary("x", 1, 1, 1), new GLPrimary("y", 1, 1)),
    [new GLCharacterFactor("eta", 1, 1, 1), new GLCharacterFactor("xi", 1, 1)]);
if (ordinary.Degree != q.Pow(3) + q.Pow(2) + q || ordinary.Terms.Count != 2 ||
    ordinary.Terms[0].Coefficient != q || ordinary.Terms[1].Coefficient != q + 1 ||
    ordinary.Terms[0].Arguments[0][0] != new GLNormPower("x", 1, 1, 0, 2))
    throw new InvalidOperationException("Installed package GL(3) ordinary character check failed.");
Console.WriteLine($"GL(3) ordinary character of degree {ordinary.Degree} has coefficients {ordinary.Terms[0].Coefficient} and {ordinary.Terms[1].Coefficient}.");

var pgl = new PGLCharacterExpression(new GLJordanClass(2, new GLPrimary("b", 2, 1)),
    [new GLCharacterFactor("eta", 2, 1)], scalarOrder: 2);
pgl.ValidateCharacterExponents(3, [2]);
if (pgl.Degree != q - 1 || pgl.Terms.Count != 2 || pgl.Terms.Any(t => t.Coefficient != -1) ||
    pgl.ScalarWeights[0] != 1 || pgl.ScalarModulus != q - 1)
    throw new InvalidOperationException("Installed package PGL(2) character descent check failed.");
Console.WriteLine($"PGL(2) cuspidal character of degree {pgl.Degree} has {pgl.Terms.Count} terms.");

var sl = new SLCharacterExpression(new GLJordanClass(2, new GLPrimary("x", 1, 2)),
    [new("eta", 2, 1)], labelPower: 1);
var restriction = sl.IrreducibleValue(3, phases: [0], exponents: [1]);
if (sl.ClassSplittingIndex(3) != 2 || sl.RestrictionIndex(3, [2]) != 2 ||
    restriction.Degree != q - 1 || restriction.Terms.Single().Coefficient != -1)
    throw new InvalidOperationException("Installed package SL(2) restriction check failed.");
Console.WriteLine($"The irreducible SL(2, 3) restriction has value {restriction.Terms[0].Coefficient} on both regular unipotent classes.");

var ordered = sl.OrderedConstituent(2, 1, [1, 0], originPower: 0);
var slConstituent = ordered.Specialize(3, phases: [0], exponents: [2]);
if (slConstituent.Value != e3 || slConstituent.Degree != 1 || ordered.Components[1].Gauss != new SLGaussProduct(2, 1))
    throw new InvalidOperationException("Installed package ordered SL(2) check failed.");
Console.WriteLine($"The SL(2, 3) constituent of index {ordered.Index} has value {slConstituent.Value} on class label {sl.LabelPower}.");

// The lift and its negative have the same unipotent part. Keep the label, origin and index.
var pslConstituent = ordered.SpecializePSL(3, phases: [0], exponents: [2]);
var translated = ordered.SpecializePSL(3, phases: [new Rational(1, 2)], exponents: [2]);
if (pslConstituent.Value != slConstituent.Value || pslConstituent.Degree != 1 ||
    translated.Value != pslConstituent.Value)
    throw new InvalidOperationException("Installed package ordered PSL(2) descent check failed.");
Console.WriteLine($"Both lifts give {pslConstituent.Value} for PSL(2, 3) constituent {ordered.Index}.");

var projective = new SLCharacterExpression(new GLJordanClass(2, new GLPrimary("b", 2, 1)),
    [new("eta", 2, 1)]);
var psl = projective.IrreduciblePSLValue(5, phases: [new Rational(1, 6)], exponents: [2]);
if (psl.Degree != q - 1 || psl.Terms.Count != 2 || psl.Terms.Any(t => t.Coefficient != -1))
    throw new InvalidOperationException("Installed package PSL(2) descent check failed.");
Console.WriteLine($"The PSL(2, 5) character of degree {psl.Degree.Evaluate(5)} has {psl.Terms.Count} formal terms.");

var green = GreenTable.GL(3);
var value = green[1, 0];
if (value != 1 - q.Pow(3) || value.Evaluate(2) != -7)
    throw new InvalidOperationException("Installed package GL(3) Green function check failed.");
Console.WriteLine($"GL(3) torus {green.RowNames[1]}, class {green.ColumnNames[0]} gives {value} (at q = 2, {value.Evaluate(2)}).");

var unitary = GreenTable.GU(3);
if (unitary[1, 0] != 1 + q.Pow(3) || unitary[1, 0].Evaluate(2) != 9 ||
    unitary.ClassSizes[2].Evaluate(2) != 54)
    throw new InvalidOperationException("Installed package GU(3) Green function check failed.");
Console.WriteLine($"GU(3) torus {unitary.RowNames[1]}, class {unitary.ColumnNames[0]} gives {unitary[1, 0]} (at q = 2, {unitary[1, 0].Evaluate(2)}).");

var characters = UnipotentValues.GL(3);
if (characters[1, 0] != q.Pow(2) + q || characters[1, 1] != q || characters[1, 1].Evaluate(3) != 3)
    throw new InvalidOperationException("Installed package GL(3) unipotent character check failed.");
Console.WriteLine($"GL(3) character {characters.RowNames[1]} has degree {characters[1, 0]} and value {characters[1, 1]} on class {characters.ColumnNames[1]}.");

var gu = UnipotentValues.GU(3);
if (gu[1, 0] != q.Pow(2) - q || gu[1, 1] != -q || gu[1, 1].Evaluate(3) != -3)
    throw new InvalidOperationException("Installed package GU(3) unipotent character check failed.");
Console.WriteLine($"GU(3) character {gu.RowNames[1]} has degree {gu[1, 0]} and value {gu[1, 1]} on class {gu.ColumnNames[1]}.");

var so = GreenTable.SO(5);
var torus = so.RowNames.ToList().IndexOf("B2:1,1|");
var form = so.ColumnNames.ToList().IndexOf("311(2)");
if (so[torus, form].Evaluate(3) != 4 || so.ClassSizes[form].Evaluate(3) != 240)
    throw new InvalidOperationException("Installed package SO(5, 3) Green function check failed.");
Console.WriteLine($"SO(5, 3) has Green value {so[torus, form].Evaluate(3)} on class 311(2).");

// Green entries use v = √q. Class sizes and unipotent character values use q.
const int spinV = 3;
const int spinQ = spinV * spinV;
var spin = GreenTable.Spin(5);
var spinCharacters = UnipotentValues.Spin(5);
var faithful = spin.RowNames.ToList().IndexOf("spin[-1]:B1:1|");
var spinCuspidal = spinCharacters.RowNames.ToList().IndexOf("(0,1,2|)");
var spinColumns = spin.ColumnNames.ToList();
var lift = spinColumns.IndexOf("221(1)");
var central = spinColumns.IndexOf("221(z)");
var onIdentityLift = spin[faithful, lift].InV.Evaluate(spinV);
var onCentralLift = spin[faithful, central].InV.Evaluate(spinV);
var onBoth = spinCharacters[spinCuspidal, lift].Evaluate(spinQ);
if (onIdentityLift != 270 || onCentralLift != -270 || spin.ClassSizes[central].Evaluate(spinQ) != 3280 ||
    onBoth != -36 || spinCharacters[spinCuspidal, lift] != spinCharacters[spinCuspidal, central])
    throw new InvalidOperationException("Installed package Spin(5, 9) table check failed.");
Console.WriteLine($"Spin(5, 9) gives {onIdentityLift} on 221(1) and {onCentralLift} on 221(z).");
Console.WriteLine($"Spin(5, 9) has cuspidal value {onBoth} on both lifts of 221.");

var soEvenField = GreenTable.SOCharacteristicTwo(5);
var soRow = soEvenField.RowNames.ToList().IndexOf("B2:1,1|");
var soMarked = soEvenField.ColumnNames.ToList().IndexOf("(22)");
var markedGreen = soEvenField[soRow, soMarked].Evaluate(4);
if (markedGreen != 25 || soEvenField.ClassSizes[soMarked].Evaluate(4) != 255 ||
    !soEvenField.EpsilonZeroParts[soMarked].SequenceEqual(new[] { 2 }))
    throw new InvalidOperationException("Installed package SO(5, 4) Green function check failed.");
Console.WriteLine($"SO(5, 4) has Green value {markedGreen} on class (22).");

var soEvenCharacters = UnipotentValues.SOCharacteristicTwo(5);
var soEvenCuspidal = soEvenCharacters.RowNames.ToList().IndexOf("(0,1,2|)");
var markedValue = soEvenCharacters[soEvenCuspidal, soMarked].Evaluate(4);
if (soEvenCharacters.ColumnNames[soMarked] != "(22)" || markedValue != -6 ||
    soEvenCharacters.ClassSizes[soMarked] != soEvenField.ClassSizes[soMarked])
    throw new InvalidOperationException("Installed package SO(5, 4) cuspidal character check failed.");
Console.WriteLine($"SO(5, 4) has cuspidal value {markedValue} on class (22).");

var soCharacters = UnipotentValues.SO(5);
var soCuspidal = soCharacters.RowNames.ToList().IndexOf("(0,1,2|)");
if (soCharacters.ColumnNames[form] != "311(2)" || soCharacters[soCuspidal, form] != q ||
    soCharacters.ClassSizes[form] != so.ClassSizes[form])
    throw new InvalidOperationException("Installed package SO(5, 3) cuspidal character check failed.");
Console.WriteLine($"SO(5, 3) has cuspidal value {soCharacters[soCuspidal, form].Evaluate(3)} on class 311(2).");

var split = GreenTable.SOPlus(8);
var splitRow = split.RowNames.ToList().IndexOf("D4:4|#0");
var plus = split.ColumnNames.ToList().IndexOf("44+");
var minus = split.ColumnNames.ToList().IndexOf("44-");
if (split[splitRow, plus].Evaluate(3) != -8 || split[splitRow, minus].Evaluate(3) != 10 ||
    split.ClassSizes[plus] != split.ClassSizes[minus])
    throw new InvalidOperationException("Installed package SO⁺(8, 3) Green function check failed.");
Console.WriteLine($"SO⁺(8, 3) gives {split[splitRow, plus].Evaluate(3)} on 44+ and {split[splitRow, minus].Evaluate(3)} on 44-.");

var splitEven = GreenTable.SOPlusCharacteristicTwo(8);
var splitEvenRow = splitEven.RowNames.ToList().IndexOf("D4:4|#0");
var splitColumns = splitEven.ColumnNames.ToList();
var markedPlus = splitColumns.IndexOf("(44)+");
var markedMinus = splitColumns.IndexOf("(44)-");
var plusGreen = splitEven[splitEvenRow, markedPlus].Evaluate(2);
var minusGreen = splitEven[splitEvenRow, markedMinus].Evaluate(2);
if (plusGreen != -3 || minusGreen != 5 ||
    splitEven.Classes[markedPlus].Geometric == splitEven.Classes[markedMinus].Geometric ||
    splitEven.ClassSizes[markedPlus].Evaluate(2) != 907200 || !splitEven.EpsilonZeroParts[markedPlus].SequenceEqual(new[] { 4 }))
    throw new InvalidOperationException("Installed package SO⁺(8, 2) Green function check failed.");
Console.WriteLine($"SO⁺(8, 2) gives {plusGreen} on (44)+ and {minusGreen} on (44)-.");

var splitEvenCharacters = UnipotentValues.SOPlusCharacteristicTwo(8);
var constituent = splitEvenCharacters.RowNames.ToList().IndexOf("(2|2)#0");
var onPlus = splitEvenCharacters[constituent, markedPlus].Evaluate(2);
var onMinus = splitEvenCharacters[constituent, markedMinus].Evaluate(2);
if (onPlus != 0 || onMinus != 4)
    throw new InvalidOperationException("Installed package SO⁺(8, 2) character check failed.");
Console.WriteLine($"SO⁺(8, 2) character (2|2)#0 gives {onPlus} on (44)+ and {onMinus} on (44)-.");

var splitCharacters = UnipotentValues.SOPlus(8);
var first = splitCharacters.RowNames.ToList().IndexOf("(2|2)#0");
var second = splitCharacters.RowNames.ToList().IndexOf("(2|2)#1");
if (splitCharacters[first, plus] != LaurentPolynomial.Zero || splitCharacters[first, minus] != q.Pow(2) ||
    splitCharacters[second, plus] != q.Pow(2) || splitCharacters[second, minus] != LaurentPolynomial.Zero)
    throw new InvalidOperationException("Installed package SO⁺(8, 3) character check failed.");
Console.WriteLine($"SO⁺(8, 3) character (2|2)#0 gives {splitCharacters[first, plus].Evaluate(3)} on 44+ and {splitCharacters[first, minus].Evaluate(3)} on 44-.");

var nonsplit = GreenTable.SOMinus(8);
var nonsplitRow = nonsplit.RowNames.ToList().IndexOf("2D4:1,1,1|1");
var left = nonsplit.ColumnNames.ToList().IndexOf("3311(11)");
var right = nonsplit.ColumnNames.ToList().IndexOf("3311(2)");
if (nonsplit[nonsplitRow, left].Evaluate(3) != 124 || nonsplit[nonsplitRow, right].Evaluate(3) != 160 ||
    nonsplit.ClassSizes[left] != nonsplit.ClassSizes[right])
    throw new InvalidOperationException("Installed package SO⁻(8, 3) Green function check failed.");
Console.WriteLine($"SO⁻(8, 3) gives {nonsplit[nonsplitRow, left].Evaluate(3)} on 3311(11) and {nonsplit[nonsplitRow, right].Evaluate(3)} on 3311(2).");

var nonsplitCharacters = UnipotentValues.SOMinus(8);
var symbol = nonsplitCharacters.RowNames.ToList().IndexOf("(1,2,3|0)");
if (nonsplitCharacters[symbol, left] != LaurentPolynomial.Zero || nonsplitCharacters[symbol, right] != q.Pow(3) ||
    nonsplitCharacters.ClassSizes[right] != nonsplit.ClassSizes[right])
    throw new InvalidOperationException("Installed package SO⁻(8, 3) character check failed.");
Console.WriteLine($"SO⁻(8, 3) character (1,2,3|0) gives {nonsplitCharacters[symbol, left].Evaluate(3)} on 3311(11) and {nonsplitCharacters[symbol, right].Evaluate(3)} on 3311(2).");

var spMixed = new SpJordanClass(6,
    [new(1, -1, 1), new(1, 1, 1)], new SpSelfDualBlock(1, 1, "2(2)"));
if (spMixed.ClassMultiplicity.Evaluate(3) != 0 || spMixed.ClassMultiplicity.Evaluate(5) != 2 ||
    spMixed.CentralizerOrder.Evaluate(5) != 240 || spMixed.ClassSize.Evaluate(5) != 1904175000000L)
    throw new InvalidOperationException("Installed package Sp(6) mixed class check failed.");
Console.WriteLine($"Sp(6, 5) has two classes of size {spMixed.ClassSize.Evaluate(5)} with this mixed profile.");

var spRegular = new SpRegularCharacterExpression(spMixed, [0], ["eta", "psi", "tau"]);
spRegular.ValidateParameters(7, phases: [new(1, 6), new(1, 8)], exponents: [1, 1, 2]);
if (spRegular.Sign != -1 || spRegular.Degree.Evaluate(7) != 47059200 ||
    spRegular.Terms.Count != 8 || spRegular.Terms[0].Coefficient != -1)
    throw new InvalidOperationException("Installed package Sp(6) regular toral character check failed.");
Console.WriteLine($"Sp(6, 7) regular toral degree {spRegular.Degree.Evaluate(7)} with {spRegular.Terms.Count} terms.");

var spLevi = new SpLeviCharacterExpression(new SpJordanClass(8, [new(1, -1, 2), new(1, 1, 2)]),
    [new("zeta", 1, -1, 2), new("alpha", 1, 1, 1, 1)]);
spLevi.ValidateParameters(5, phases: [new(1, 4), new(1, 6)], exponents: [2, 1]);
if (spLevi.Sign != -1 || spLevi.Degree.Evaluate(5) != 33058509120L || spLevi.Terms.Count != 17 ||
    spLevi.Terms[1].Coefficient != new Rational(1, 2) || spLevi.Terms[1].Arguments[1][0].NormFromDegree != 2)
    throw new InvalidOperationException("Installed package Sp(8) Levi character check failed.");
Console.WriteLine($"Sp(8, 5) Levi character degree {spLevi.Degree.Evaluate(5)} with {spLevi.Terms.Count} terms.");

var spResidual = new SpUniformResidual(rank: 1, characterIndex: 0);
var withResidual = new SpLeviCharacterExpression(
    new SpJordanClass(4, [new(1, -1, 1)], new SpSelfDualBlock(1, 1, "11")), spResidual, [new("eta", 1, -1, 1)]);
withResidual.ValidateParameters(5, phases: [new(1, 6)], exponents: [1]);
if (spResidual.RowName != "11" || withResidual.Sign != -1 || withResidual.Degree != q.Pow(4) - q.Pow(3) + q.Pow(2) - q ||
    withResidual.Terms.Count != 3 || withResidual.Terms[0].Coefficient != 1 - q)
    throw new InvalidOperationException("Installed package Sp(4) uniform residual character check failed.");
Console.WriteLine($"Sp(4) residual row {spResidual.RowName} gives degree {withResidual.Degree}.");

var spCuspidalResidual = new SpResidualCharacter(rank: 2, characterIndex: 5);
foreach (var (minusLabel, expected) in new[] { ("2(11)", q - 1), ("2(2)", -q - 1) })
{
    var mixedClass = new SpJordanClass(6, [new(1, 1, 1)], new(1, 1, "2(11)"), new(-1, 1, minusLabel));
    var mixedRow = new SpLeviCharacterExpression(mixedClass, spCuspidalResidual, [new("eta", 1, 1, 1)]);
    mixedRow.ValidateParameters(5, phases: [new(1, 4)], exponents: [1]);
    if (spCuspidalResidual.IsUniform || mixedRow.Terms.Count != 2 || mixedRow.Terms.Any(t => 2 * t.Coefficient != expected))
        throw new InvalidOperationException("Installed package Sp(6) paired local trace check failed.");
    Console.WriteLine($"Sp(6) component {minusLabel} gives twice the first coefficient {2 * mixedRow.Terms[0].Coefficient}.");
}

var spOrdered = new SpInvolutionSeriesExpression(
    new SpJordanClass(4, [new(1, 1, 1)], new SpSelfDualBlock(1, 1, "2(11)")),
    new SpUniformOrthogonalSymbol([2], [0]), []);
spOrdered.ValidateParameters(5, phases: [new(1, 4)], exponents: []);
var spOrderedTerm = spOrdered.Branches[0].Terms.Single();
if (spOrdered.Negative.WittSign != 1 || 2 * spOrdered.Degree != q.Pow(2) + 1 ||
    2 * spOrderedTerm.RationalPart != 1 || 2 * spOrderedTerm.GaussCoefficient != 1 ||
    2 * spOrdered.Branches[1].Terms.Single().GaussCoefficient != -1 ||
    spOrderedTerm.QuadraticPowers.Single() != new SpQuadraticPower("x1", (q - 1) * new Rational(1, 2)))
    throw new InvalidOperationException("Installed package Sp(4) ordered orthogonal character check failed.");
Console.WriteLine($"Sp(4) ordered orthogonal character has twice the degree {2 * spOrdered.Degree}.");

var spOrthogonal = new SpOrthogonalCharacterExpression(
    new SpJordanClass(8, [], new(1, 3, "42(11,11)"), new(-1, 1, "2(2)")),
    new SpOrthogonalSymbol([0, 1, 2], [3]), []);
foreach (var branch in spOrthogonal.Branches)
{
    var term = branch.Terms.Single();
    var expected = (branch.QMod4 == 1 ? 1 : -1) * (q.Pow(3) + q);
    if (spOrthogonal.NegativeSymbol.WittSign != -1 || 4 * term.RationalPart != expected ||
        2 * term.GaussCoefficient != -q)
        throw new InvalidOperationException("Installed package Sp(8) orthogonal character check failed.");
    Console.WriteLine($"Sp(8) at q = {branch.QMod4} mod 4 gives 4A = {4 * term.RationalPart}.");
}

var spCombined = new SpOrthogonalCharacterExpression(
    new SpJordanClass(14, [new(1, 1, 1)], new SpSelfDualBlock(1, 6, "642(11,11,11)")),
    new SpOrthogonalSymbol([0, 1, 2], [3]), [new("eta", 1, 1, 1)], new SpResidualCharacter(2, 5));
spCombined.ValidateParameters(5, phases: [new(1, 4)], exponents: [1]);
foreach (var branch in spCombined.Branches)
{
    var term = branch.Terms[0];
    var delta = branch.QMod4 == 1 ? 1 : -1;
    if (spCombined.PositiveCharacter?.RowName != "(0,1,2|)" || term.Arguments[0][0].Orbit != "x1" ||
        8 * term.RationalPart != delta * q.Pow(7) - q.Pow(4) ||
        8 * term.GaussCoefficient != q.Pow(5) - delta * q.Pow(4))
        throw new InvalidOperationException("Installed package Sp(14) combined character check failed.");
    Console.WriteLine($"Sp(14) at q = {branch.QMod4} mod 4 gives 8A = {8 * term.RationalPart}.");
}

var spAtNine = spCombined.Specialize(9, phases: [new(1, 8)], exponents: [1]);
var eighthRoot = Cyclotomic.RootOfUnity(8);
if (spAtNine.Value.Radicand != 1 || spAtNine.Value.Constant != 616734 * (eighthRoot + eighthRoot.Conjugate()))
    throw new InvalidOperationException("Installed package Sp(14, 9) specialization check failed.");
Console.WriteLine($"Sp(14, 9) mixed character value {spAtNine.Value}.");

var spLabel = new SpJordanClass(8, [new(2, -1, 1)], new SpSelfDualBlock(-1, 2, "22(11)"));
var spExpression = new SpDeligneLusztigExpression(spLabel, [0, 1], ["eta", "psi", "tau"]);
if (!spExpression.CharacterModuli.SequenceEqual([q.Pow(2) + 1, q - 1, q - 1]) ||
    spExpression.Terms.Count != 4 || spExpression.TrivialCharacterValue != 12 * q + 4 ||
    spExpression.Terms[3].Atoms[0] != new SpTorusCharacterAtom("eta", 2, -1, "x1", 4, 1, true, null) ||
    spExpression.Terms[3].Atoms[1].Root != -1 || spExpression.Terms[3].Atoms[2].Root != -1)
    throw new InvalidOperationException("Installed package Sp(8) signed torus check failed.");
Console.WriteLine($"Sp(8) has four torus terms with coefficient {spExpression.Terms[0].Coefficient}.");

var spColumn = UnipotentValues.SpOnClass(new SpJordanClass(4, [], new(1, 1, "2(11)"), new(-1, 1, "2(2)")));
if (spColumn.RowNames[5] != "(0,1,2|)" || 2 * spColumn[5] != -q - 1)
    throw new InvalidOperationException("Installed package Sp(4) cuspidal value check failed.");
Console.WriteLine($"Sp(4) cuspidal value on opposite component labels is {spColumn[5]}.");

var sp = GreenTable.Sp(4);
var v = LaurentPolynomial.Variable;
if (sp.ColumnNames[5] != "4(11)" || sp.ColumnNames[6] != "4(2)" ||
    sp[5, 5].InV != v || sp[5, 6].InV != -v ||
    sp[5, 5].InV.Evaluate(3) != 3)
    throw new InvalidOperationException("Installed package Sp(4) Green function check failed.");
Console.WriteLine($"Sp(4) row {sp.RowNames[5]} gives {sp[5, 5]} and {sp[5, 6]} on the two regular classes, with v = √q.");

var gsp = GreenTable.GSp(4);
if (gsp.ColumnNames[4] != "4" || gsp[0, 3].Evaluate(3) != 16 ||
    gsp.ClassSizes[4].Evaluate(3) != 5760)
    throw new InvalidOperationException("Installed package GSp(4) Green function check failed.");
Console.WriteLine($"GSp(4) has one regular class of size {gsp.ClassSizes[4]}.");

var adjoint = GreenTable.PSp(2);
if (adjoint.ColumnNames.Count != 2 || adjoint.ColumnNames[1] != "2" ||
    adjoint.ClassSizes[1].Evaluate(3) != 8 || adjoint[0, 0].Evaluate(3) != 4)
    throw new InvalidOperationException("Installed package adjoint PSp Green function check failed.");
Console.WriteLine($"PGSp(2, 3) has one regular unipotent class of size {adjoint.ClassSizes[1].Evaluate(3)}.");

var cuspidal = UnipotentValues.Sp(4);
if (cuspidal.RowNames[5] != "(0,1,2|)" || cuspidal.ColumnNames[2] != "1111" ||
    cuspidal[5, 2] != half * q * (q - 1).Pow(2) || cuspidal[5, 3].Evaluate(3) != -3)
    throw new InvalidOperationException("Installed package Sp(4) cuspidal character check failed.");
Console.WriteLine($"Sp(4) character {cuspidal.RowNames[5]} has degree {cuspidal[5, 2]} and value {cuspidal[5, 3]} on class {cuspidal.ColumnNames[3]}.");

var gspCharacters = UnipotentValues.GSp(4);
if (gspCharacters.RowNames[5] != "(0,1,2|)" || gspCharacters.ColumnNames[3] != "211" ||
    gspCharacters[5, 3].Evaluate(3) != -3 || gspCharacters.ClassSizes[3].Evaluate(3) != 80)
    throw new InvalidOperationException("Installed package GSp(4) cuspidal character check failed.");
Console.WriteLine($"GSp(4) at q = 3 has cuspidal value {gspCharacters[5, 3].Evaluate(3)} on class 211.");

var adjointCharacters = UnipotentValues.PSp(4);
if (adjointCharacters.RowNames[5] != "(0,1,2|)" || adjointCharacters.ColumnNames[3] != "211" ||
    adjointCharacters[5, 3] != half * (q - q.Pow(2)) || adjointCharacters.ClassSizes[3].Evaluate(3) != 80)
    throw new InvalidOperationException("Installed package PGSp(4) cuspidal character check failed.");
Console.WriteLine($"PGSp(4, 3) has cuspidal value {adjointCharacters[5, 3].Evaluate(3)} on class 211.");

var even = GreenTable.SpCharacteristicTwo(4);
if (even.ColumnNames[1] != "22" || even.ColumnNames[2] != "(22)" ||
    even.EpsilonZeroParts[2].Single() != 2 || even.RowNames[5] != "C0:|" ||
    even[5, 4] != q || even[5, 5] != -q || even[5, 5].Evaluate(4) != -4)
    throw new InvalidOperationException("Installed package characteristic-two Sp(4) check failed.");
Console.WriteLine($"Sp(4) in characteristic two has columns {string.Join(", ", even.ColumnNames)}.");

var evenGsp = GreenTable.GSpCharacteristicTwo(4);
var regular = evenGsp.ColumnNames.ToList().IndexOf("4(2)");
var row = evenGsp.RowNames.ToList().IndexOf("C0:|");
if (evenGsp[row, regular].Evaluate(2) != -2 || evenGsp.ClassSizes[regular].Evaluate(2) != 90)
    throw new InvalidOperationException("Installed package characteristic-two GSp(4) Green function check failed.");
Console.WriteLine($"GSp(4) at q = 2 has Green value {evenGsp[row, regular].Evaluate(2)} on class 4(2).");

var evenAdjoint = GreenTable.PSpCharacteristicTwo(4);
if (evenAdjoint.RowNames[5] != "C0:|" || evenAdjoint.ColumnNames[5] != "4(2)" ||
    evenAdjoint[5, 5].Evaluate(4) != -4 || evenAdjoint.ClassSizes[5].Evaluate(4) != 30600)
    throw new InvalidOperationException("Installed package PGSp(4, 4) Green function check failed.");
Console.WriteLine($"PGSp(4, 4) has Green value {evenAdjoint[5, 5].Evaluate(4)} on class 4(2).");

var evenCharacters = UnipotentValues.SpCharacteristicTwo(4);
if (evenCharacters.RowNames[5] != "(0,1,2|)" || evenCharacters.EpsilonZeroParts[2].Single() != 2 ||
    evenCharacters[5, 1] != half * q || evenCharacters[5, 2] != half * (q - q.Pow(2)) ||
    evenCharacters[5, 1].Evaluate(4) != 2 || evenCharacters[5, 2].Evaluate(4) != -6)
    throw new InvalidOperationException("Installed package characteristic-two Sp(4) character check failed.");
Console.WriteLine($"Sp(4) at q = 4 has cuspidal values {evenCharacters[5, 1].Evaluate(4)} on 22 and {evenCharacters[5, 2].Evaluate(4)} on (22).");

var evenGspCharacters = UnipotentValues.GSpCharacteristicTwo(4);
var cuspidalRow = evenGspCharacters.RowNames.ToList().IndexOf("(0,1,2|)");
var marked = evenGspCharacters.ColumnNames.ToList().IndexOf("(22)");
if (evenGspCharacters[cuspidalRow, regular].Evaluate(2) != -1 || evenGspCharacters.ClassSizes[regular].Evaluate(2) != 90 ||
    evenGspCharacters.EpsilonZeroParts[marked].Single() != 2 || evenGspCharacters[cuspidalRow, marked].Evaluate(4) != -6)
    throw new InvalidOperationException("Installed package characteristic-two GSp(4) character check failed.");
Console.WriteLine($"GSp(4) at q = 2 has cuspidal value {evenGspCharacters[cuspidalRow, regular].Evaluate(2)} on class 4(2).");

var evenAdjointCharacters = UnipotentValues.PSpCharacteristicTwo(4);
if (evenAdjointCharacters.RowNames[5] != "(0,1,2|)" || evenAdjointCharacters.ColumnNames[2] != "(22)" ||
    evenAdjointCharacters.EpsilonZeroParts[2].Single() != 2 || evenAdjointCharacters.ClassSizes[2].Evaluate(4) != 255 ||
    evenAdjointCharacters[5, 1].Evaluate(4) != 2 || evenAdjointCharacters[5, 2].Evaluate(4) != -6)
    throw new InvalidOperationException("Installed package PGSp(4, 4) cuspidal character check failed.");
Console.WriteLine($"PGSp(4, 4) has cuspidal value {evenAdjointCharacters[5, 2].Evaluate(4)} on class (22).");
