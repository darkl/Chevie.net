namespace Chevie;

// ReturnPoint.ts and PacketShape.ts (MIT, PROVENANCE.md). The spinor of
// a transporter and the reduced lift index do not change the SO column.
internal static class SpinVectorColumns
{
    internal static SOOddJordanClass Odd(SpinVectorClass vector, SpPrimary[] free, string? minusOneLabel)
    {
        var plus = new SOOddSelfDualBlock(1, Choice(vector, vector.Positive!));
        var minus = vector.Negative == null ? null : new SOOddSelfDualBlock(-1, Choice(vector, vector.Negative));
        if (minusOneLabel != null && (minus == null || !minus.Labels.Contains(minusOneLabel)))
            throw new ArgumentException("The connected label must lie over the negative Cayley class.", nameof(minusOneLabel));
        return new(vector.Dimension, free, plus, minus, preserveOrder: true);
    }

    internal static SOEvenJordanClass Even(SpinVectorClass vector, SpPrimary[] free)
    {
        var plus = vector.Positive == null ? null : new SOEvenBlock(Choice(vector, vector.Positive));
        var minus = vector.Negative == null ? null : new SOEvenBlock(Choice(vector, vector.Negative));
        if (vector.Orientation == SOOrientation.Odd)
        {
            if (minus != null) minus = minus.At(1);
            else if (plus != null) plus = plus.At(1);
        }
        return new(vector.Dimension, vector.WittSign, free, plus, minus, vector.Orientation, preserveOrder: true);
    }

    private static OrthogonalBlockChoice Choice(SpinVectorClass vector, SpinFixedPrimary block)
    {
        var rank = block.Dimension / 2;
        var field = vector.Field;
        var determinant = block.DeterminantSign * field.MinusPower(rank);
        int? form = block.Dimension % 2 == 0 ? determinant : null;
        // In B normalize the odd fixed space itself. Its even complement
        // uses the determinant of the whole space, including the free tori.
        // The D convention uses the polar matrix twice the quadratic matrix.
        var scale = form == null ? determinant : vector.Dimension % 2 == 0 ? field.TwoSign
            : vector.DeterminantSign * field.MinusPower(vector.Dimension / 2);
        var component = Component(block, field, scale, form == -1);
        return OrthogonalBlockChoice.Enumerate(rank, form).FirstOrDefault(c =>
            c.Partition.SequenceEqual(block.Partition) && (c.Data?.Classes[c.Columns[0]].Component ?? 0) == component)
            ?? throw new InvalidOperationException("No connected SO column has the specified primitive forms.");
    }

    private static int Component(SpinFixedPrimary block, SpinField field, int scale, bool nonsplit)
    {
        var flips = new int[block.Signs.Count];
        var i = 0;
        var prior = 0;
        // Signs are given longest first. The split middle lines alternate
        // from the shortest length, which also carries the nonsplit change.
        foreach (var group in block.Partition.Where(j => j % 2 == 1).GroupBy(j => j).Reverse())
        {
            var m = group.Count();
            var exponent = (long)m * (group.Key / 2 + prior) + (long)m * (m - 1) / 2;
            var sign = block.Signs[^(i + 1)] * (m % 2 == 0 ? 1 : scale) * field.MinusPower((int)(exponent % 2));
            if (nonsplit && i == 0) sign = -sign;
            flips[i++] = sign == -1 ? 1 : 0;
            prior += m;
        }
        // For three and four singleton chains use the dual Springer
        // interval basis. In all cases the determinant fixes the last bit.
        if (prior == 3 && flips is [var a, var b, _]) return 2 * b + (a ^ b);
        if (prior == 4 && flips is [var u, var v, var w, _]) return 4 * w + 2 * (v ^ w) + (u ^ v);
        var component = 0;
        for (var j = 0; j + 1 < flips.Length; j++) component = checked(2 * component + flips[j]);
        return component;
    }
}
