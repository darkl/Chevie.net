namespace Chevie;

// OrthogonalCharacterExpression.ts and OrthogonalTraceMatches.ts (MIT, see PROVENANCE.md).
internal static class SOEvenLocalization
{
    internal static IReadOnlyList<SOEvenCharacterTerm> Compute(SOEvenJordanClass label,
        SOEvenCharacterFamily row, int maximumTerms) => Collect(label, row, maximumTerms).EvenTerms();

    internal static OrthogonalCharacterSums Collect(SOEvenJordanClass label, SOEvenCharacterFamily row, int maximumTerms)
    {
        var green = new OrthogonalGreen();
        var linear = new SpTorusGreen();
        var degrees = label.Primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        var sums = new OrthogonalCharacterSums(maximumTerms);
        var expansion = row.ExpansionFor(maximumTerms);
        if (expansion.Count > maximumTerms)
            throw new InvalidOperationException("The Fourier/Jordan expansion exceeds maximumTerms.");
        var count = 0;
        foreach (var column in expansion)
        {
            var names = column.Cycles.Select(c => c.Factor >= 0 ? row.Factors[c.Factor].Character
                : row.Positive != null && row.Negative != null && c.Factor == -1 ? "@negative" : string.Empty).ToArray();
            var cycles = column.Cycles.Select((c, i) => new SpTorusPoints.Cycle(c.Length, c.Sign, names[i])).ToArray();
            IReadOnlyList<SpDeligneLusztigTerm> matches;
            var reversed = (row.Orientation == SOOrientation.Odd) ^ column.ReverseOrthogonalFrame;
            if (!column.IsNonuniform)
            {
                var chart = TorusChart.SignedCycles(column.Cycles.Select(c => (c.Length, c.Sign)).ToArray(), reversed);
                matches = SOEvenTorusPoints.Match(label, chart, green, linear, maximumTerms);
            }
            else matches = Traces(label, column, cycles, green, linear, maximumTerms);
            foreach (var match in matches)
            {
                if (++count > maximumTerms)
                    throw new InvalidOperationException("The localized ordinary sum exceeds maximumTerms.");
                // Transport the first character with the reversed embedding.
                // Constants ±1 are their own inverses in either frame.
                var atoms = match.Atoms.Select((a, i) => a with {
                    Character = names[i],
                    Inverted = a.Inverted ^ (!column.IsNonuniform && reversed && i == 0 && a.Root == null)
                }).ToArray();
                var (arguments, key) = OrthogonalCharacterArithmetic.Arguments(atoms, row.Factors, degrees);
                var (sign, minusOne, powers) = OrthogonalCharacterArithmetic.Spinor(label.Primary,
                    label.Negative?.Rank ?? 0, label.Negative?.WittSign, atoms,
                    row.Positive != null && row.Negative != null, row.SpinorTwist);
                minusOne ^= column.DefectQuadraticMinusOne;
                sums.Add(key, column.Coefficient * match.Coefficient * sign, arguments, powers, minusOne);
            }
        }
        return sums;
    }

    private static IReadOnlyList<SpDeligneLusztigTerm> Traces(SOEvenJordanClass label, SOEvenFourierTerm column,
        SpTorusPoints.Cycle[] cycles, OrthogonalGreen green, SpTorusGreen linear, int maximumTerms)
    {
        var positiveDefect = column.Defects.Count == 0 ? column.Height : column.Defects[0];
        var negativeDefect = column.Defects.Count == 0 ? column.Height : column.Defects[1];
        var blocks = new List<SpTorusPoints.Block>();
        foreach (var (name, p) in label.Primary)
            blocks.Add(new(p.Multiplicity, p.Degree, p.Sign, name, null, linear.Linear(p)));
        if (!Append(label.Positive, 1, positiveDefect) || !Append(label.Negative, -1, negativeDefect)) return [];
        // Each signed defect supplies its local Witt/chain sign. The principal
        // transports at defect zero are summed before this nonuniform trace.
        return SpTorusPoints.MatchBlocks(blocks, cycles, maximumTerms, LaurentPolynomial.One);

        bool Append(SOEvenBlock? block, int root, int defect)
        {
            if (block == null) return defect == 0;
            var reserve = checked(defect * defect) / 2;
            if (block.Rank < reserve || Math.Abs(defect) > 1 && block.Choice.Identity) return false;
            blocks.Add(new(block.Rank - reserve, 1, null, null, root,
                parts => green.Value(block.Choice, defect, parts), defect == 0 ? block.WittSign : null));
            return true;
        }
    }
}
