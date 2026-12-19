namespace Chevie;

// Uniform specialization of TsChevie SymplecticCharacterExpression.ts and
// EvenMixedPositions.ts, using ClassicalSymbols.ts (MIT, see PROVENANCE.md).
/// <summary>A uniform unipotent character of the residual Sp factor in an odd-characteristic Levi series.</summary>
/// <remarks>
/// The index refers to the full unipotent catalog, including unsupported rows.
/// A singleton Fourier family gives one defect-one almost character. Other
/// families require nonuniform contributions and are rejected.
/// </remarks>
public sealed class SpUniformResidual
{
    private readonly Bipartition shape;

    /// <summary>Positive residual rank r, contributing r to the total symplectic rank.</summary>
    public int Rank { get; }

    /// <summary>Zero-based row in <see cref="UnipotentValues.Sp(int)"/> for dimension 2r.</summary>
    public int CharacterIndex { get; }

    /// <summary>Normalized row symbol, or the rank-one partition label 11 or 2.</summary>
    public string RowName { get; }

    /// <summary>Selects a uniform row by its original catalog index.</summary>
    /// <param name="rank">Half the dimension of the residual symplectic factor.</param>
    /// <param name="characterIndex">Index in full table order. Rank one has Steinberg first, then the trivial character.</param>
    /// <exception cref="ArgumentOutOfRangeException">The rank is nonpositive or the row is outside the catalog.</exception>
    /// <exception cref="NotSupportedException">The row belongs to a nonsingleton Fourier family.</exception>
    public SpUniformResidual(int rank, int characterIndex)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(characterIndex);
        Rank = rank;
        CharacterIndex = characterIndex;
        var weyl = new SignedCharacters();
        if (rank == 1)
        {
            var names = BCLabels.RankOne(includeCuspidal: false).Names;
            ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(characterIndex, names.Count);
            RowName = names[characterIndex];
            shape = weyl.Bipartitions(1)[1 - characterIndex];
            return;
        }

        var symbols = BCCharacters.Symbols(rank, weyl);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(characterIndex, symbols.Length);
        var symbol = symbols[characterIndex];
        if (!BCCharacters.IsUniform(symbol))
            throw new NotSupportedException($"Residual row {symbol.Name} requires a nonuniform correction.");

        // The catalog starts with defect one in signed Weyl character order.
        RowName = symbol.Name;
        shape = weyl.Bipartitions(rank)[characterIndex];
    }

    // By transitivity expand the residual almost character into trivial
    // torus inductions. Each signed cycle type has weight χ(w)/|C_W(w)|.
    internal IEnumerable<(int[] Cycles, Rational Weight)> TorusExpansion()
    {
        var weyl = new SignedCharacters();
        foreach (var pair in weyl.Bipartitions(Rank))
        {
            var trace = weyl.Character(shape, pair);
            if (!trace.IsZero) yield return (pair.SignedLengths(), new Rational(trace, pair.Centralizer()));
        }
    }
}
