namespace Chevie;

// GOCharacterExpression.ts and GOInducedExpression.ts (MIT, PROVENANCE.md).
internal static class GOValueLocalization
{
    internal static IReadOnlyList<GOCharacterTerm> Compute(GOCharacterFamily row, GOJordanClass label, int residue, int budget)
    {
        var sums = new GSpTermCollector(budget, sort: false);
        var count = 0;
        void Add(GSOValueLocalization.Trace t)
        {
            if (++count > budget) throw new InvalidOperationException("The complete GO expression exceeds maximumTerms.");
            sums.Add(t.MinusOne && residue == 3 ? -t.Coefficient : t.Coefficient, t.Arguments, t.Powers,
                GSOArguments.Key(t.MinusOne, t.Arguments, t.Powers));
        }
        if (label.DeterminantSign == 1)
        {
            var classes = new GSOClassCatalog(label.Catalog.Dimension, label.Catalog.WittSign,
                label.Catalog.MultiplierSquareClass, residue);
            var first = new GSOJordanClass(classes, new(label.Profile), label.ScalarOrder, label.Orientation!.Value);
            foreach (var t in GSOValueLocalization.Native(row.Connected, first, budget)) Add(t);
            if (row.Extension == GOExtension.Induced)
            {
                // Nonsquare graph orientation acts on the marked class frame.
                var point = row.GraphAction == OrthogonalGraphAction.Orientation &&
                    label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare
                    ? new GSOJordanClass(classes, new(label.Profile), label.ScalarOrder,
                        first.Orientation == SOOrientation.Odd ? SOOrientation.Even : SOOrientation.Odd)
                    : first;
                var second = ReferenceEquals(point, first) ? row.Restriction[1] : row.Connected;
                foreach (var t in GSOValueLocalization.Native(second, point, budget)) Add(t);
            }
        }
        else if (row.Extension != GOExtension.Induced)
        {
            if (label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare)
                foreach (var t in GOOuterOrdinary.Compute(row.Connected, (int)row.Extension, label, budget)) Add(t);
            else
            {
                var root = new CharacterArgument.Eigenvalue("c", 1);
                var offset = GSOArguments.ScalarOffset(row.Orthogonal);
                foreach (var orthogonal in row.Connected.Restriction)
                {
                    var extension = (int)row.Extension *
                        (orthogonal.Constituent == 1 && orthogonal.SpinorTwist ? -1 : 1);
                    foreach (var t in GOOuterIsometry.Compute(orthogonal, extension, label, budget))
                    {
                        var arguments = t.Arguments.Select((a, i) => CharacterArguments.Product(a,
                            CharacterArguments.Power(root, orthogonal.Factors[i].Multiplicity))).Append(GSOArguments.Mu).ToArray();
                        var powers = t.Powers.AsEnumerable();
                        if (!offset.IsZero) powers = powers.Append(new(root, offset));
                        Add(new(t.Coefficient, arguments, powers.ToArray(), t.MinusOne));
                    }
                }
            }
        }
        return sums.Terms(static (c, a, p) => new GOCharacterTerm(c, a, p));
    }
}
