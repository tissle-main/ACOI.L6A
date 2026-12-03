using System;

namespace ACOI.L6A.Components.Services;

public sealed class AdaptiveFilterService
{
    public SimulationResult Run(SimulationParameters parameters)
    {
        Validate(parameters);

        int n = parameters.FilterLength;
        int length = parameters.SampleCount;
        double fs = parameters.SamplingFrequency;
        double amplitude = parameters.Amplitude;
        double signalFrequency = parameters.SignalFrequency;

        // Reference white noise r(n): zero mean and unit variance.
        var referenceNoise = GenerateStandardNormal(length, parameters.Seed);

        // Unknown acoustic/noise path. Its output is the noise component
        // added to the useful signal in d(n).
        double[] unknownPath = { 0.80, -0.45, 0.25, 0.12, -0.08 };
        var disturbance = ApplyFir(referenceNoise, unknownPath);

        var usefulSignal = new double[length];
        var observedSignal = new double[length];

        // s(n) = A1 * cos(2*pi*f1/fs * n),  d(n) = s(n) + x_f(n)   (6.28)-(6.30)
        for (int k = 0; k < length; k++)
        {
            usefulSignal[k] = amplitude * Math.Cos(2.0 * Math.PI * signalFrequency * k / fs);
            observedSignal[k] = usefulSignal[k] + disturbance[k];
        }

        var rls = RunRls(referenceNoise, observedSignal, n, parameters.Lambda, parameters.InitialP);

        int steadyStart = (int)(length * 0.75);

        return new SimulationResult
        {
            ReferenceNoise = referenceNoise,
            Disturbance = disturbance,
            UsefulSignal = usefulSignal,
            ObservedSignal = observedSignal,
            RlsNoiseEstimate = rls.NoiseEstimate,
            RlsError = rls.Error,
            RlsCoefficients = rls.Coefficients,
            Lambda = parameters.Lambda,
            InitialP = parameters.InitialP,
            InputNoiseMean = Mean(referenceNoise),
            InputNoiseVariance = Variance(referenceNoise),
            RlsSteadyStateMse = MeanSquareError(rls.Error, usefulSignal, steadyStart),
            SamplingFrequency = fs,
            FilterLength = n,
            SampleCount = length,
            SteadyStartIndex = steadyStart
        };
    }

    /// <summary>
    /// RLS algorithm (lab 6, formulas 6.22-6.24, with forgetting factor 6.26-6.27).
    /// h(-1) = 0, P(-1) = p0 * I.
    /// y(k) = X^t(k) h(k-1);  e(k) = d(k) - y(k)
    /// K(k) = P(k-1) X(k) / (lambda + X^t(k) P(k-1) X(k))
    /// P(k) = [P(k-1) - K(k) X^t(k) P(k-1)] / lambda
    /// h(k) = h(k-1) + K(k) e(k)     (the sign in (6.24) of the manual is a typo: must be "+")
    /// </summary>
    private static (double[] NoiseEstimate, double[] Error, double[] Coefficients)
        RunRls(double[] x, double[] desired, int filterLength, double lambda, double initialP)
    {
        int length = x.Length;
        int n = filterLength;

        var h = new double[n];
        var y = new double[length];
        var error = new double[length];

        var p = new double[n, n];
        for (int i = 0; i < n; i++)
            p[i, i] = initialP;

        var xk = new double[n];     // X(k) = [x(k), x(k-1), ..., x(k-N+1)]^t
        var pxk = new double[n];    // P(k-1) X(k)
        var gain = new double[n];   // K(k)

        for (int k = 0; k < length; k++)
        {
            for (int i = 0; i < n; i++)
                xk[i] = k - i >= 0 ? x[k - i] : 0.0;

            // Output and error signal using h(k-1).
            double output = 0.0;
            for (int i = 0; i < n; i++)
                output += h[i] * xk[i];

            double e = desired[k] - output;
            y[k] = output;
            error[k] = e;

            // P(k-1) * X(k)
            for (int i = 0; i < n; i++)
            {
                double sum = 0.0;
                for (int j = 0; j < n; j++)
                    sum += p[i, j] * xk[j];
                pxk[i] = sum;
            }

            // Gain vector K(k).
            double denominator = lambda;
            for (int i = 0; i < n; i++)
                denominator += xk[i] * pxk[i];

            for (int i = 0; i < n; i++)
                gain[i] = pxk[i] / denominator;

            // Coefficient update.
            for (int i = 0; i < n; i++)
                h[i] += gain[i] * e;

            // P is symmetric, so X^t P(k-1) = (P(k-1) X)^t = pxk^t.
            // The update is symmetrised to suppress rounding drift.
            for (int i = 0; i < n; i++)
            {
                for (int j = i; j < n; j++)
                {
                    double a = (p[i, j] - gain[i] * pxk[j]) / lambda;
                    double b = (p[j, i] - gain[j] * pxk[i]) / lambda;
                    double v = 0.5 * (a + b);
                    p[i, j] = v;
                    p[j, i] = v;
                }
            }
        }

        return (y, error, h);
    }

    private static double[] GenerateStandardNormal(int length, int seed)
    {
        var random = new Random(seed);
        var values = new double[length];

        // Box-Muller transform.
        for (int i = 0; i < length; i += 2)
        {
            double u1 = 1.0 - random.NextDouble();
            double u2 = 1.0 - random.NextDouble();
            double radius = Math.Sqrt(-2.0 * Math.Log(u1));
            double angle = 2.0 * Math.PI * u2;

            values[i] = radius * Math.Cos(angle);
            if (i + 1 < length)
                values[i + 1] = radius * Math.Sin(angle);
        }

        // Normalize the finite sample to have exactly zero mean and unit
        // population variance, matching the lab's stated noise model.
        double mean = Mean(values);
        for (int i = 0; i < length; i++)
            values[i] -= mean;

        double variance = Variance(values);
        double scale = variance > 0 ? 1.0 / Math.Sqrt(variance) : 1.0;
        for (int i = 0; i < length; i++)
            values[i] *= scale;

        return values;
    }

    private static double[] ApplyFir(double[] input, double[] coefficients)
    {
        var output = new double[input.Length];
        for (int k = 0; k < input.Length; k++)
            for (int i = 0; i < coefficients.Length; i++)
                if (k - i >= 0)
                    output[k] += coefficients[i] * input[k - i];
        return output;
    }

    private static double Mean(double[] values)
    {
        double sum = 0;
        foreach (double value in values) sum += value;
        return sum / values.Length;
    }

    private static double Variance(double[] values)
    {
        double mean = Mean(values);
        double sum = 0;
        foreach (double value in values) sum += (value - mean) * (value - mean);
        return sum / values.Length;
    }

    private static double MeanSquareError(double[] estimate, double[] target, int start)
    {
        double sum = 0;
        int count = estimate.Length - start;
        for (int i = start; i < estimate.Length; i++)
        {
            double difference = estimate[i] - target[i];
            sum += difference * difference;
        }
        return sum / Math.Max(1, count);
    }

    private static void Validate(SimulationParameters p)
    {
        if (p.FilterLength is < 25 or > 55)
            throw new ArgumentOutOfRangeException(nameof(p.FilterLength), "N має бути в межах 25–55.");
        if (p.SampleCount is < 1024 or > 2048)
            throw new ArgumentOutOfRangeException(nameof(p.SampleCount), "L має бути в межах 1024–2048.");
        if (p.SamplingFrequency is not (2000 or 4000 or 8000 or 16000))
            throw new ArgumentOutOfRangeException(nameof(p.SamplingFrequency), "Допустимі частоти: 2, 4, 8 або 16 кГц.");
        if (!(p.Amplitude is 0.5 or 1.0 or 1.5 or 2.0))
            throw new ArgumentOutOfRangeException(nameof(p.Amplitude), "A₁ має бути 0.5, 1.0, 1.5 або 2.0 В.");
        if (p.SignalFrequency is not (500 or 1000 or 2000 or 4000))
            throw new ArgumentOutOfRangeException(nameof(p.SignalFrequency), "f₁ має бути 0.5, 1, 2 або 4 кГц.");
        if (p.SignalFrequency >= p.SamplingFrequency / 2.0)
            throw new ArgumentOutOfRangeException(nameof(p.SignalFrequency),
                "f₁ має бути меншою за fₛ/2 (умова Найквіста).");
        if (!(p.Lambda > 0.0 && p.Lambda <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(p.Lambda), "Коефіцієнт забування λ має задовольняти 0 < λ ≤ 1.");
        if (!(p.InitialP > 0.0))
            throw new ArgumentOutOfRangeException(nameof(p.InitialP), "Початкове значення діагоналі P(−1) має бути додатним.");
    }
}

public sealed class SimulationParameters
{
    public int FilterLength { get; set; } = 35;
    public int SampleCount { get; set; } = 2048;
    public int SamplingFrequency { get; set; } = 8000;
    public double Amplitude { get; set; } = 1.5;
    public int SignalFrequency { get; set; } = 1000;
    public double Lambda { get; set; } = 1.0;
    public double InitialP { get; set; } = 1000.0;
    public int Seed { get; set; } = 4357;
}

public sealed class SimulationResult
{
    public double[] ReferenceNoise { get; init; } = [];
    public double[] Disturbance { get; init; } = [];
    public double[] UsefulSignal { get; init; } = [];
    public double[] ObservedSignal { get; init; } = [];
    public double[] RlsNoiseEstimate { get; init; } = [];
    public double[] RlsError { get; init; } = [];
    public double[] RlsCoefficients { get; init; } = [];
    public double Lambda { get; init; }
    public double InitialP { get; init; }
    public double InputNoiseMean { get; init; }
    public double InputNoiseVariance { get; init; }
    public double RlsSteadyStateMse { get; init; }
    public double SamplingFrequency { get; init; }
    public int FilterLength { get; init; }
    public int SampleCount { get; init; }
    public int SteadyStartIndex { get; init; }
}
