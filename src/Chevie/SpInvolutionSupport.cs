namespace Chevie;

// OrderedSymbolExpansion.ts and InvolutionSeriesPositions.ts in TsChevie
// (MIT, see PROVENANCE.md). For Fourier columns of defects 2a+1 and 2b,
// transport the signed index b according to the parity of a.
internal readonly record struct SpInvolutionSupport
{
    private SpTraceSeries Plus { get; }
    private SpTraceSeries Minus { get; }

    internal SpInvolutionSupport(int a, int b)
    {
        var signed = a % 2 == 0 ? b : -b;
        Plus = new(Height(a - signed));
        Minus = new(Height(a + signed));

        static int Height(int x) => Math.Max(x, -x - 1);
    }

    internal int TotalRank => Plus.LocalRank + Minus.LocalRank;
    internal SpTraceSeries At(int root) => root == 1 ? Plus : Minus;

    internal bool Fits(SpJordanClass label) =>
        FitsRoot(label, 1, Plus.LocalRank) && FitsRoot(label, -1, Minus.LocalRank);

    private static bool FitsRoot(SpJordanClass label, int root, int rank) =>
        rank == 0 || label.SelfDual.Any(b => b.Root == root && b.Rank >= rank);

    // For t = h(h+1)/2 and e = 1² + ... + h², each local shift is
    // q^((t−e)/2). The seed G^E, E = e₊ + e₋, contributes (δq)^floor(E/2)
    // and one remaining G when E is odd. Thus the net q exponent is
    // floor((t₊ + t₋)/2), and t₊ + t₋ = a(a+1) + b².
    internal LaurentPolynomial Shift => LaurentPolynomial.Variable.Pow(TotalRank / 2);
    internal bool HasGaussRoot => TotalRank % 2 != 0;

    // Waldspurger §13.2 in the split IC frame. Each height congruent
    // to two modulo four contributes one extra δ = (−1)^((q−1)/2).
    internal int DeltaExponent => (Squares(Plus.H) + Squares(Minus.H)) / 2
        + Plus.LocalRank + SplitParity(Plus.H) + SplitParity(Minus.H);

    private static int Squares(int h) => h * (h + 1) * (2 * h + 1) / 6;
    private static int SplitParity(int h) => h % 4 == 2 ? 1 : 0;
}
