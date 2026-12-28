namespace Chevie;

// SignedBlockMatching.ts and SignedCycleMatching.ts in TsChevie (MIT, see PROVENANCE.md).
internal static class SpTorusPoints
{
    // A cycle covering k copies of a primary orbit returns with sign ε^k.
    internal static int ReturnSign(int sign, int k) => k % 2 == 0 ? 1 : sign;

    internal readonly record struct Cycle(int Length, int Sign, string Character)
    {
        // Only the named inducing cycles contribute determinant arguments.
        internal bool IsResidual => Character.Length == 0;

        internal static Cycle Residual(int signedLength) =>
            new(Math.Abs(signedLength), Math.Sign(signedLength), string.Empty);
    }

    // Each trace orbit is distinct in SpJordanClass. Each self-dual root
    // occurs at most once, so assignments and phases uniquely specify points.
    internal sealed class Block(int capacity, int degree, int? returnSign, string? orbit, int? root,
        Func<int[], LaurentPolynomial>? green, int? requiredSign = null,
        Func<int[], DeterminantTransport>? transports = null, int? phases = null,
        Func<int, int, int, bool>? phaseParity = null)
    {
        private readonly SortedDictionary<int[], DeterminantTransport> values = new(TypeAPrimaryGreen.CycleOrder);
        private readonly List<int> cycles = [];
        private int remaining = capacity;

        internal int? Root => root;
        internal bool Complete => remaining == 0 &&
            (requiredSign == null || cycles.Aggregate(1, (v, c) => v * Math.Sign(c)) == requiredSign);
        internal bool FixedSpace => requiredSign != null;
        internal bool PhaseIsOdd(int length, int sign, int phase)
        {
            if (phaseParity != null) return phaseParity(length, sign, phase);
            if (returnSign == null) return false;
            var copies = length / degree;
            var odd = degree % 2 == 1 && copies % 2 == 1 && phase % 2 == 1;
            if (returnSign == -1)
            {
                odd ^= degree % 2 == 1 && copies / 2 % 2 == 1;
                odd ^= copies % 2 == 1 && phase / 2 % 2 == 1;
            }
            return odd;
        }

        internal bool SelfDual => root.HasValue;
        internal int Phases => phases ?? (SelfDual ? 1 : 2 * degree);

        internal SpTorusCharacterAtom Atom(string character, int length, int sign, int phase) =>
            new(character, length, sign, orbit, returnSign == -1 ? 2L * degree : degree,
                phase / 2, phase % 2 != 0, root);

        internal bool Accepts(int length, int sign)
        {
            if (length % degree != 0 || length / degree > remaining) return false;
            return returnSign is null || sign == ReturnSign(returnSign.Value, length / degree);
        }

        internal void Add(int length, int sign)
        {
            remaining -= length / degree;
            cycles.Add(sign * (length / degree));
        }

        internal void RemoveLast()
        {
            remaining += Math.Abs(cycles[^1]);
            cycles.RemoveAt(cycles.Count - 1);
        }

        internal DeterminantTransport Coefficient()
        {
            var key = cycles.Order().ToArray();
            if (values.TryGetValue(key, out var value)) return value;
            return values[key] = transports != null ? transports(key)
                : new(green!(key), LaurentPolynomial.Zero);
        }
    }

    internal static IReadOnlyList<SpDeligneLusztigTerm> Match(SpJordanClass label, TorusChart chart, int maximumTerms) =>
        Match(label, new SpTorusGreen(), chart.Degrees.Select((length, i) =>
            new Cycle(length, chart.Signs[i], chart.Characters[i])).ToArray(), maximumTerms);

    // Levi expansions may repeat a character across several relative cycles.
    // Reuse local Green columns across the expansion, retaining each cycle slot.
    internal static IReadOnlyList<SpDeligneLusztigTerm> Match(SpJordanClass label, SpTorusGreen green,
        IReadOnlyList<Cycle> cycles, int maximumTerms, SpTraceSeries series = default,
        SpInvolutionSupport? support = null)
        => MatchClass(label.Primary, label.SelfDual, green, cycles, maximumTerms, series, support, characteristicTwo: false);

    // The single characteristic-two fixed space contains the whole cuspidal
    // rank h(h+1). The relative Green column is unshifted; its normalization is q^(h(h+1)/2).
    internal static IReadOnlyList<SpDeligneLusztigTerm> Match(SpCharacteristicTwoJordanClass label, SpTorusGreen green,
        IReadOnlyList<Cycle> cycles, int maximumTerms, SpTraceSeries series) =>
        MatchClass(label.Primary, label.SelfDual == null ? [] : [label.SelfDual.Basis],
            green, cycles, maximumTerms, series, null, characteristicTwo: true);

    private static IReadOnlyList<SpDeligneLusztigTerm> MatchClass(
        IReadOnlyList<(string Orbit, SpPrimary Block)> primary, IReadOnlyList<SpSelfDualBlock> selfDual,
        SpTorusGreen green, IReadOnlyList<Cycle> cycles, int maximumTerms, SpTraceSeries series,
        SpInvolutionSupport? support, bool characteristicTwo)
    {
        var blocks = new List<Block>();
        foreach (var (orbit, p) in primary)
            blocks.Add(new(p.Multiplicity, p.Degree, p.Sign, orbit, null, green.Linear(p)));
        foreach (var b in selfDual)
        {
            var t = characteristicTwo ? 2 * series.LocalRank : support?.At(b.Root).LocalRank ?? series.LocalRank;
            if (t > b.Rank) return [];
            blocks.Add(new(b.Rank - t, 1, null, null, b.Root, green.SelfDual(b, t)));
        }
        if (characteristicTwo && series.LocalRank > 0 && selfDual.Count == 0) return [];
        return MatchBlocks(blocks, cycles, maximumTerms, support?.Shift ?? series.Shift,
            characteristicTwo ? null : (block, cycle) => cycle.Sign < 0 && (support is { } ordered
                ? block.Root is int root && ordered.At(root).Twist
                : series.Twist && block.SelfDual != cycle.IsResidual), support != null);
    }

    // Shared allocation for Sp and odd SO. A fixed orthogonal block can
    // constrain its total torus sign before its Green column is evaluated.
    internal static IReadOnlyList<SpDeligneLusztigTerm> MatchBlocks(IReadOnlyList<Block> blocks,
        IReadOnlyList<Cycle> cycles, int maximumTerms, LaurentPolynomial shift,
        Func<Block, Cycle, bool>? twist = null, bool omitZero = false, bool? reverse = null)
    {
        return MatchBlocks(blocks, cycles, maximumTerms, shift,
            static (b, c, p) => b.Atom(c.Character, c.Length, c.Sign, p),
            static (coefficient, atoms) => new SpDeligneLusztigTerm(coefficient, atoms), twist, omitZero, reverse);
    }

    // The term factory must snapshot the reused point buffer before retaining it.
    internal static IReadOnlyList<TTerm> MatchBlocks<TPoint, TTerm>(IReadOnlyList<Block> blocks,
        IReadOnlyList<Cycle> cycles, int maximumTerms, LaurentPolynomial shift,
        Func<Block, Cycle, int, TPoint> point, Func<LaurentPolynomial, TPoint[], TTerm> term,
        Func<Block, Cycle, bool>? twist = null, bool omitZero = false, bool? reverse = null)
    {
        var terms = new List<TTerm>();
        var atoms = new TPoint[cycles.Count];
        for (var i = 0; i < atoms.Length; i++)
            if (!blocks.Any(b => b.Accepts(cycles[i].Length, cycles[i].Sign)))
                return Array.Empty<TTerm>();

        var fixedSpace = blocks.Any(b => b.FixedSpace);
        void Assign(int position, int phaseSign, bool odd)
        {
            if (position == atoms.Length)
            {
                if (blocks.Any(b => !b.Complete) || reverse != null && !fixedSpace && odd) return;
                if (terms.Count >= maximumTerms)
                    throw new InvalidOperationException("The symbolic torus sum exceeds maximumTerms.");
                var product = DeterminantTransport.One;
                foreach (var block in blocks) product = product.Multiply(block.Coefficient());
                var coefficient = (phaseSign == 1 ? shift : -shift) *
                    (reverse == null ? product.Total : odd ? product.Reversed : product.Direct);
                if (!omitZero || !coefficient.IsZero) terms.Add(term(coefficient, atoms));
                return;
            }

            var cycle = cycles[position];
            var (length, sign, character) = cycle;
            foreach (var block in blocks)
            {
                if (!block.Accepts(length, sign)) continue;
                var negate = twist?.Invoke(block, cycle) ?? false;
                block.Add(length, sign);
                for (var phase = 0; phase < block.Phases; phase++)
                {
                    atoms[position] = point(block, cycle, phase);
                    var before = terms.Count;
                    Assign(position + 1, negate ? -phaseSign : phaseSign,
                        odd ^ (reverse != null && block.PhaseIsOdd(length, sign, phase)));
                    // Feasibility depends on remaining capacities, never the chosen phase.
                    if (reverse == null && terms.Count == before) break;
                }
                block.RemoveLast();
            }
        }

        Assign(0, 1, reverse ?? false);
        return terms.AsReadOnly();
    }
}
