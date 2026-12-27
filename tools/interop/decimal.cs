// Run with the .NET 10 SDK. The four words use the GetBits order.
using System;
using System.Globalization;
CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;

string Words(decimal x) => string.Join(",", Array.ConvertAll(decimal.GetBits(x), n => n.ToString("x8")));
for (byte scale = 0; scale <= 28; scale++) {
    foreach (bool negative in new[] { false, true }) {
        foreach (decimal x in new[] {
            new decimal(0,0,0,negative,scale),
            new decimal(12300,0,0,negative,scale),
            new decimal(-1,-1,-1,negative,scale)
        }) {
            foreach (decimal y in new[] { 0m, 1.25m, -3m }) {
                Console.Write($"{Words(x)} {Words(y)}");
                foreach (var op in new Func<decimal>[] { () => x + y, () => x - y, () => x * y, () => x / y, () => x % y }) {
                    try { Console.Write($" {op()}"); }
                    catch (DivideByZeroException) { Console.Write(" zero"); }
                    catch (OverflowException) { Console.Write(" range"); }
                }
                Console.WriteLine();
            }
        }
    }
}
