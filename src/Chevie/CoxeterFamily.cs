namespace Chevie;

/// <summary>Polymorphic Cartan conventions for the finite crystallographic families.</summary>
public abstract class CoxeterFamily
{
    public int Rank { get; }
    public abstract string Symbol { get; }
    public string Name => Symbol + Rank;
    public CartanMatrix Cartan => new(CreateEntries());
    protected CoxeterFamily(int rank, int minimumRank)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, minimumRank);
        Rank = rank;
    }
    protected abstract int[,] CreateEntries();
    protected static int[,] Diagonal(int rank)
    {
        var matrix = new int[rank, rank];
        for (var i = 0; i < rank; i++) matrix[i, i] = 2;
        return matrix;
    }
    protected static void Connect(int[,] matrix, int a, int b) => matrix[a, b] = matrix[b, a] = -1;
    protected static int[,] Chain(int rank)
    {
        var matrix = Diagonal(rank);
        for (var i = 1; i < rank; i++) Connect(matrix, i - 1, i);
        return matrix;
    }

    public static CoxeterFamily A(int rank) => new AFamily(rank);
    public static CoxeterFamily B(int rank) => new BFamily(rank);
    public static CoxeterFamily C(int rank) => new CFamily(rank);
    public static CoxeterFamily D(int rank) => new DFamily(rank);
    public static CoxeterFamily E(int rank) => new EFamily(rank);
    public static CoxeterFamily F4() => new FFamily();
    public static CoxeterFamily G2() => new GFamily();

    private sealed class AFamily(int rank) : CoxeterFamily(rank, 0)
    {
        public override string Symbol => "A";
        protected override int[,] CreateEntries() => Chain(Rank);
    }
    private sealed class BFamily(int rank) : CoxeterFamily(rank, 1)
    {
        public override string Symbol => "B";
        protected override int[,] CreateEntries()
        {
            var matrix = Chain(Rank);
            if (Rank > 1) matrix[0, 1] = -2;
            return matrix;
        }
    }
    private sealed class CFamily(int rank) : CoxeterFamily(rank, 1)
    {
        public override string Symbol => "C";
        protected override int[,] CreateEntries()
        {
            var matrix = Chain(Rank);
            if (Rank > 1) matrix[1, 0] = -2;
            return matrix;
        }
    }
    private sealed class DFamily(int rank) : CoxeterFamily(rank, 2)
    {
        public override string Symbol => "D";
        protected override int[,] CreateEntries()
        {
            var matrix = Diagonal(Rank);
            if (Rank > 2) { Connect(matrix, 0, 2); Connect(matrix, 1, 2); }
            for (var i = 3; i < Rank; i++) Connect(matrix, i - 1, i);
            return matrix;
        }
    }
    private sealed class EFamily : CoxeterFamily
    {
        public EFamily(int rank) : base(rank, 6) => ArgumentOutOfRangeException.ThrowIfGreaterThan(rank, 8);
        public override string Symbol => "E";
        protected override int[,] CreateEntries()
        {
            var matrix = Diagonal(Rank);
            Connect(matrix, 0, 2);
            Connect(matrix, 1, 3);
            for (var i = 3; i < Rank; i++) Connect(matrix, i - 1, i);
            return matrix;
        }
    }
    private sealed class FFamily() : CoxeterFamily(4, 4)
    {
        public override string Symbol => "F";
        protected override int[,] CreateEntries()
        {
            var matrix = Chain(4);
            matrix[2, 1] = -2;
            return matrix;
        }
    }
    private sealed class GFamily() : CoxeterFamily(2, 2)
    {
        public override string Symbol => "G";
        protected override int[,] CreateEntries() => new[,] { { 2, -1 }, { -3, 2 } };
    }
}
