namespace Chevie;

/// <summary>One rational isometry mark before the common GO similitude action.</summary>
/// <remarks>Square classes distinguish two even spaces from two odd spaces.
/// Quadratic returns retain the parity of their dimension and any even Witt form.</remarks>
public abstract class GOClassMark
{
    private protected GOClassMark() { }

    /// <summary>Two even fixed spaces on the proper square-multiplier chart.</summary>
    public sealed class Square : GOClassMark
    {
        /// <summary>Full isometry orbit on the positive space, when occupied.</summary>
        public SOEvenBlock? Positive { get; }
        /// <summary>Full isometry orbit on the negative space, when occupied.</summary>
        public SOEvenBlock? Negative { get; }
        /// <summary>SO orientations fused into this full GO class, retaining very-even labels.</summary>
        public IReadOnlyList<SOOrientation> Orientations { get; }
        internal Square(SOEvenBlock? positive, SOEvenBlock? negative, SOOrientation first) =>
            (Positive, Negative, Orientations) = (positive, negative, Array.AsReadOnly(first == SOOrientation.Unique ?
                new[] { SOOrientation.Unique } : new[] { SOOrientation.Even, SOOrientation.Odd }));
    }

    /// <summary>Two odd fixed spaces on the determinant-reversing square chart.</summary>
    public sealed class SquareOuter : GOClassMark
    {
        /// <summary>Odd positive-root space, including a line.</summary>
        public SOOddBlock Positive { get; }
        /// <summary>Odd negative-root space, including a line.</summary>
        public SOOddBlock Negative { get; }
        /// <summary>Discriminant sign on the positive space in the selected field residue and ambient form.</summary>
        public int PositiveDiscriminantSign { get; }
        /// <summary>Discriminant sign on the negative space; a common similitude reverses both signs.</summary>
        public int NegativeDiscriminantSign { get; }
        internal SquareOuter(SOOddBlock positive, SOOddBlock negative, int alpha, int beta) =>
            (Positive, Negative, PositiveDiscriminantSign, NegativeDiscriminantSign) = (positive, negative, alpha, beta);
    }

    /// <summary>An even orthogonal return over the quadratic field on the proper nonsquare chart.</summary>
    public sealed class Nonsquare : GOClassMark
    {
        /// <summary>Even return with its actual Witt form, or null if absent.</summary>
        public SOEvenBlock? Exchanged { get; }
        /// <summary>Both proper orientations fused in GO, even when the return is absent.</summary>
        public IReadOnlyList<SOOrientation> Orientations { get; } = Array.AsReadOnly(new[] { SOOrientation.Even, SOOrientation.Odd });
        internal Nonsquare(SOEvenBlock? exchanged) => Exchanged = exchanged;
    }

    /// <summary>An odd orthogonal return over the quadratic field on the determinant-reversing chart.</summary>
    public sealed class NonsquareOuter : GOClassMark
    {
        /// <summary>Odd return, including rank zero for a quadratic-field line.</summary>
        public SOOddBlock Exchanged { get; }
        internal NonsquareOuter(SOOddBlock exchanged) => Exchanged = exchanged;
    }
}
