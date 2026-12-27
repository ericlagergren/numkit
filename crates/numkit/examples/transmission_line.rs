//! Follow the impedance seen along a transmission line with an unmatched load.
use numkit::{Complex, Rounding, d128, dec};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Ohms = Complex<d128>;

struct Line {
    /// Characteristic impedance.
    impedance: Ohms,
    load: Ohms,
    /// Attenuation in nepers per wavelength.
    loss: d128,
}

impl Line {
    /// Z = Z₀ (Zₗ + Z₀ tanh γℓ) / (Z₀ + Zₗ tanh γℓ), with ℓ in wavelengths
    /// and γ = α + 2πj per wavelength.
    fn input(&self, wavelengths: d128) -> Result<Ohms> {
        let turn = dec!(2 as d128) * d128::try_pi()?;
        let gamma = Complex::new(self.loss * wavelengths, turn * wavelengths);
        let t = gamma.try_tanh()?;
        let (z0, zl) = (self.impedance, self.load);
        Ok(z0 * (zl + z0 * t) / (z0 + zl * t))
    }
}

fn main() -> Result<()> {
    // A 50 Ω cable feeding 100 + 50j Ω.
    let ohms = |re, im| Complex::new(re, im);
    let ideal = Line {
        impedance: ohms(dec!(50 as d128), d128::ZERO),
        load: ohms(dec!(100 as d128), dec!(50 as d128)),
        loss: d128::ZERO,
    };
    let lossy = Line {
        loss: dec!(0.2 as d128),
        ..ideal
    };
    let show = |z: Ohms| -> Result<String> {
        let [re, im] = [z.re, z.im].map(|x| x.try_quantize(4, Rounding::HalfEven));
        Ok(format!("{}{:+}j", re?, im?))
    };
    println!("wavelengths\tlossless\tlossy");
    for length in [
        dec!(0 as d128),
        dec!(0.125 as d128),
        dec!(0.25 as d128),
        dec!(0.375 as d128),
        dec!(0.5 as d128),
        dec!(20 as d128),
    ] {
        let (a, b) = (ideal.input(length)?, lossy.input(length)?);
        println!("{length}\t{}\t{}", show(a)?, show(b)?);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Complex, Line, Ohms, Result, d128, dec};

    fn line(loss: d128) -> Line {
        Line {
            impedance: Complex::new(dec!(50 as d128), d128::ZERO),
            load: Complex::new(dec!(100 as d128), dec!(50 as d128)),
            loss,
        }
    }

    fn assert_close(a: Ohms, b: Ohms) -> Result<()> {
        assert!((a - b).try_abs()? < dec!(1e-28 as d128), "{a} and {b}");
        Ok(())
    }

    #[test]
    fn quarter_and_half_waves() -> Result<()> {
        let line = line(d128::ZERO);
        // A quarter wave inverts the load to Z₀²/Zₗ, although tanh has a
        // pole there. A half wave repeats the load.
        let inverted = line.impedance * line.impedance / line.load;
        assert_close(line.input(dec!(0.25 as d128))?, inverted)?;
        assert_close(line.input(dec!(0.5 as d128))?, line.load)?;
        assert_close(line.input(d128::ZERO)?, line.load)
    }

    #[test]
    fn agrees_with_the_reflected_wave() -> Result<()> {
        // Independently, Z = Z₀ (1 + Γ e^(−2γℓ)) / (1 − Γ e^(−2γℓ)) with
        // reflection coefficient Γ = (Zₗ − Z₀)/(Zₗ + Z₀).
        let one = Complex::new(d128::ONE, d128::ZERO);
        let minus_two = dec!(-2 as d128);
        for loss in [d128::ZERO, dec!(0.2 as d128), dec!(3 as d128)] {
            let line = line(loss);
            let (z0, zl) = (line.impedance, line.load);
            for k in ["0.01", "0.125", "0.3", "0.7", "2.6"] {
                let k: d128 = k.parse()?;
                let turn = dec!(2 as d128) * d128::try_pi()?;
                let decay = Complex::new(minus_two * loss * k, minus_two * turn * k).try_exp()?;
                let wave = (zl - z0) / (zl + z0) * decay;
                assert_close(line.input(k)?, z0 * (one + wave) / (one - wave))?;
            }
        }
        Ok(())
    }

    #[test]
    fn heavy_loss_hides_the_load() -> Result<()> {
        let line = line(dec!(40 as d128));
        assert_close(line.input(d128::ONE)?, line.impedance)
    }
}
