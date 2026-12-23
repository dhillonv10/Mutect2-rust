//! Differential tests against values produced by the real Java code (tests/java/Gen.java).
mod common;
use common::*;
use m2_math::mathutils as mu;
use m2_math::pairhmm;
use m2_math::random::{self, JavaRandom};
use m2_math::somatic_likelihoods as sl;
use std::collections::BTreeMap;

#[test]
fn java_util_random() {
    let text = data("random.txt");
    let mut n_gatk = 0;
    for line in text.lines() {
        let mut it = line.split('\t');
        let head = it.next().unwrap();
        let mut rng = if head == "seed" { JavaRandom::new(it.next().unwrap().parse().unwrap()) } else { JavaRandom::gatk() };
        let global = head == "gatk";
        if global {
            random::reset_random_generator();
            n_gatk += 1;
        }
        for tok in it {
            let (k, v) = tok.split_once(':').unwrap();
            match k {
                "i" => {
                    assert_eq!(rng.next_int(), v.parse::<i32>().unwrap());
                    if global {
                        assert_eq!(random::with_random_generator(|r| r.next_int()), v.parse::<i32>().unwrap());
                    }
                }
                "d" => {
                    assert_eq!(rng.next_double().to_bits(), pf(v).to_bits());
                    if global {
                        assert_eq!(random::with_random_generator(|r| r.next_double()).to_bits(), pf(v).to_bits());
                    }
                }
                "l" => assert_eq!(rng.next_long(), v.parse::<i64>().unwrap()),
                "z" => assert_eq!(rng.next_boolean() as i32, v.parse::<i32>().unwrap()),
                "g" => {
                    let g = rng.next_gaussian();
                    let w = pf(v);
                    assert!((g - w).abs() <= 4.0 * f64::EPSILON * w.abs().max(1.0), "gaussian {g} vs {w}");
                }
                "f" => assert_eq!(rng.next_float().to_bits(), v.parse::<f32>().unwrap().to_bits()),
                _ => {
                    let bound: i32 = k[1..].parse().unwrap();
                    let got = rng.next_int_bound(bound);
                    assert_eq!(got, v.parse::<i32>().unwrap(), "bound {bound}");
                    if global {
                        assert_eq!(random::with_random_generator(|r| r.next_int_bound(bound)), got);
                    }
                }
            }
        }
    }
    assert_eq!(n_gatk, 2);
}

#[test]
fn gamma_grid() {
    let text = data("gamma.txt");
    let (mut dg, mut lg) = (Dev::default(), Dev::default());
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let x = pf(f[0]);
        if f[1] != "skip" {
            dg.check(&format!("digamma({x:e})"), mu::digamma(x), pf(f[1]), 1e-13);
        }
        lg.check(&format!("logGamma({x:e})"), mu::log_gamma(x), pf(f[2]), 1e-13);
    }
    dg.report("digamma");
    lg.report("logGamma");
    assert!(dg.n > 4000 && lg.n > 4000);
    // tighter, purely relative check
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let x = pf(f[0]);
        let (g, w) = (mu::log_gamma(x), pf(f[2]));
        if w.is_finite() && w.abs() > 1e-3 {
            assert!(((g - w) / w).abs() < 1e-12, "logGamma({x}) {g} {w}");
        }
        if f[1] != "skip" {
            let (g, w) = (mu::digamma(x), pf(f[1]));
            if w.is_finite() && w.abs() > 1e-3 {
                assert!(((g - w) / w).abs() < 1e-12, "digamma({x}) {g} {w}");
            }
        }
    }
    assert_eq!(mu::digamma(0.0), f64::NEG_INFINITY);
    assert!(mu::digamma(f64::NAN).is_nan());
}

#[test]
fn math_fixtures() {
    let text = data("math.txt");
    let mut devs: BTreeMap<String, Dev> = BTreeMap::new();
    let tol = 2e-14;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (name, args, res) = (f[0], f[1], f[2]);
        let dev = devs.entry(name.to_string()).or_default();
        let what = format!("{name}({args})");
        let mut scalar = |got: f64| dev.check(&what, got, pf(res), tol);
        match name {
            "const" => {
                let got = match args {
                    "LOG10_ONE_HALF" => mu::LOG10_ONE_HALF,
                    "LOG10_ONE_THIRD" => mu::LOG10_ONE_THIRD,
                    "LOG_ONE_THIRD" => mu::LOG_ONE_THIRD,
                    "LOG_2" => mu::LOG_2,
                    "INV_LOG_2" => mu::INV_LOG_2,
                    "LOG_10" => mu::LOG_10,
                    "INV_LOG_10" => mu::INV_LOG_10,
                    "LOG10_E" => mu::LOG10_E,
                    "LOG_ONE_HALF" => mu::LOG_ONE_HALF,
                    "PHRED_TO_LOG_PROB_MULTIPLIER" => mu::PHRED_TO_LOG_PROB_MULTIPLIER,
                    "LOG_PROB_TO_PHRED_MULTIPLIER" => mu::LOG_PROB_TO_PHRED_MULTIPLIER,
                    "MIN_LOG10_SCALED_QUAL" => mu::MIN_LOG10_SCALED_QUAL,
                    "INITIAL_CONDITION_LOG10" => pairhmm::initial_condition_log10(),
                    "HALF_LOG_2_PI" => 0.9189385332046727,
                    _ => panic!("unknown const {args}"),
                };
                assert_eq!(got.to_bits(), pf(res).to_bits(), "const {args}");
            }
            "log10SumLog10" => scalar(mu::log10_sum_log10(&pfs(args))),
            "log10sumLog10" => scalar(mu::log10sum_log10(&pfs(args))),
            "approximateLog10SumLog10" => scalar(mu::approximate_log10_sum_log10(&pfs(args))),
            "logSumExp" => scalar(mu::log_sum_exp(&pfs(args))),
            "maxElementIndex" => assert_eq!(mu::max_element_index(&pfs(args)), res.parse::<usize>().unwrap()),
            "sum" => assert_eq!(mu::sum(&pfs(args)).to_bits(), pf(res).to_bits()),
            "normalizeLog10" => dev.check_all(&what, &mu::normalize_log10(&pfs(args)), &pfs(res), tol),
            "normalizeFromLog10ToLinearSpace" => dev.check_all(&what, &mu::normalize_from_log10_to_linear_space(&pfs(args)), &pfs(res), tol),
            "normalizeLog" => dev.check_all(&what, &mu::normalize_log(&pfs(args)), &pfs(res), tol),
            "normalizeFromLogToLinearSpace" => dev.check_all(&what, &mu::normalize_from_log_to_linear_space(&pfs(args)), &pfs(res), tol),
            "scaleLogSpaceArrayForNumericalStability" => {
                let mut v = pfs(args);
                mu::scale_log_space_array_for_numerical_stability(&mut v);
                dev.check_all(&what, &v, &pfs(res), 0.0);
            }
            "log10SumLog10_2" => {
                let a = pfs(args);
                scalar(mu::log10_sum_log10_2(a[0], a[1]))
            }
            "approximateLog10SumLog10_2" => {
                let a = pfs(args);
                scalar(mu::approximate_log10_sum_log10_2(a[0], a[1]))
            }
            "logSumLog" => {
                let a = pfs(args);
                scalar(mu::log_sum_log(a[0], a[1]))
            }
            "phredSum" => scalar(mu::phred_sum(&pfs(args))),
            "log10SumLog10_3" => {
                let a = pfs(args);
                scalar(mu::log10_sum_log10_3(a[0], a[1], a[2]))
            }
            "approximateLog10SumLog10_3" => {
                let a = pfs(args);
                scalar(mu::approximate_log10_sum_log10_3(a[0], a[1], a[2]))
            }
            "approximateLog10SumLog10_range" | "log10SumLog10_range" => {
                let mut p = args.splitn(3, ',');
                let from: usize = p.next().unwrap().parse().unwrap();
                let to: usize = p.next().unwrap().parse().unwrap();
                let a = pfs(p.next().unwrap());
                if name.starts_with("approx") {
                    scalar(mu::approximate_log10_sum_log10_range(&a, from, to))
                } else {
                    scalar(mu::log10_sum_log10_range(&a, from, to))
                }
            }
            "normalizeSumToOne" => dev.check_all(&what, &mu::normalize_sum_to_one(&pfs(args)), &pfs(res), 0.0),
            "effectiveMultinomialWeights" => dev.check_all(&what, &mu::Dirichlet::new(&pfs(args)).effective_multinomial_weights(), &pfs(res), 1e-12),
            "effectiveLog10MultinomialWeights" => dev.check_all(&what, &mu::Dirichlet::new(&pfs(args)).effective_log10_multinomial_weights(), &pfs(res), 1e-12),
            "effectiveLogMultinomialWeights" => {
                dev.check_all(&what, &mu::Dirichlet::new(&pfs(args)).effective_log_multinomial_weights(), &pfs(res), 1e-12);
                dev.check_all(&what, &sl::dirichlet_expectation_of_log(&pfs(args)), &pfs(res), 1e-12);
            }
            "meanWeights" => dev.check_all(&what, &mu::Dirichlet::new(&pfs(args)).mean_weights(), &pfs(res), 0.0),
            "log10MeanWeights" => dev.check_all(&what, &mu::Dirichlet::new(&pfs(args)).log10_mean_weights(), &pfs(res), tol),
            "logDirichletNormalization" => scalar(sl::log_dirichlet_normalization(&pfs(args))),
            "dirichletMultinomial" => {
                let (p, c) = args.split_once(';').unwrap();
                dev.check(&what, mu::dirichlet_multinomial(&pfs(p), &pis(c)), pf(res), 1e-11)
            }
            "median_int" => assert_eq!(mu::median_int(&pis(args)), res.parse::<i32>().unwrap(), "{what}"),
            "median_collection" => assert_eq!(mu::median_collection(&pis(args)).to_bits(), pf(res).to_bits(), "{what}"),
            "arrayMax_int" => assert_eq!(mu::array_max_int(&pis(args)), res.parse::<i32>().unwrap()),
            "arrayMin_int" => assert_eq!(mu::array_min_int(&pis(args)), res.parse::<i32>().unwrap()),
            "maxElementIndex_int" => assert_eq!(mu::max_element_index_int(&pis(args)), res.parse::<usize>().unwrap()),
            "minElementIndex_int" => assert_eq!(mu::min_element_index_int(&pis(args)), res.parse::<usize>().unwrap()),
            "secondSmallestMinusSmallest" => assert_eq!(mu::second_smallest_minus_smallest(&pis(args), -7), res.parse::<i32>().unwrap()),
            "normalizePLs" => assert_eq!(mu::normalize_pls(&pis(args)), pis(res)),
            "log1mexp" => scalar(mu::log1mexp(pf(args))),
            "log10OneMinusPow10" => scalar(mu::log10_one_minus_pow10(pf(args))),
            "log10OneMinusX" => scalar(mu::log10_one_minus_x(pf(args))),
            "errorProbToQual" => assert_eq!(mu::error_prob_to_qual(pf(args)) as i32, res.parse::<i32>().unwrap(), "{what}"),
            "errorProbToQual_max" => {
                let (p, m) = args.split_once(',').unwrap();
                assert_eq!(mu::error_prob_to_qual_max(pf(p), m.parse().unwrap()) as i32, res.parse::<i32>().unwrap(), "{what}")
            }
            "trueProbToQual" => assert_eq!(mu::true_prob_to_qual(pf(args)) as i32, res.parse::<i32>().unwrap(), "{what}"),
            "phredScaleErrorRate" => scalar(mu::phred_scale_error_rate(pf(args))),
            "phredScaleCorrectRate" => scalar(mu::phred_scale_correct_rate(pf(args))),
            "phredScaleLog10ErrorRate" => scalar(mu::phred_scale_log10_error_rate(pf(args))),
            "phredScaleLog10CorrectRate" => scalar(mu::phred_scale_log10_correct_rate(pf(args))),
            "fastBernoulliEntropy" => assert_eq!(mu::fast_bernoulli_entropy(pf(args)).to_bits(), pf(res).to_bits()),
            "roundToNDecimalPlaces" => {
                let (v, n) = args.split_once(',').unwrap();
                assert_eq!(mu::round_to_n_decimal_places(pf(v), n.parse().unwrap()).to_bits(), pf(res).to_bits(), "{what}")
            }
            "fastRound" => assert_eq!(mu::fast_round(pf(args)), res.parse::<i32>().unwrap()),
            "log10Gamma" => dev.check(&what, mu::log10_gamma(pf(args)), pf(res), 1e-12),
            "log10ToLog" => assert_eq!(mu::log10_to_log(pf(args)).to_bits(), pf(res).to_bits()),
            "logToLog10" => assert_eq!(mu::log_to_log10(pf(args)).to_bits(), pf(res).to_bits()),
            "logProbToPhred" => assert_eq!(mu::log_prob_to_phred(pf(args)).to_bits(), pf(res).to_bits()),
            "qual" => {
                let q: u8 = args.parse().unwrap();
                let w = pfs(res);
                let got = [
                    mu::qual_to_error_prob(q),
                    mu::qual_to_prob(q),
                    mu::qual_to_prob_log10(q),
                    mu::qual_to_error_prob_log10(q as f64),
                    mu::qual_to_log_error_prob(q as f64),
                    mu::qual_to_log_prob(q),
                    mu::qual_to_error_prob_f64(q as f64 + 0.37),
                    mu::qual_to_prob_f64(q as f64 + 0.37),
                ];
                dev.check_all(&what, &got, &w, 1e-15);
            }
            "boundQual" => {
                let q: i32 = args.parse().unwrap();
                let w = pis(res);
                assert_eq!(mu::bound_qual(q, mu::MAX_SAM_QUAL_SCORE) as i32, w[0]);
                assert_eq!(mu::bound_qual(q, 200) as i32, w[1]);
            }
            "digamma_int" => dev.check(&what, mu::digamma_int(args.parse().unwrap()), pf(res), 1e-13),
            "factorialLog" => scalar(mu::factorial_log(args.parse().unwrap())),
            "binomialCoefficientLog" => {
                let a = pis(args);
                dev.check(&what, mu::binomial_coefficient_log(a[0], a[1]), pf(res), 1e-13)
            }
            "matchToMatchProb" => {
                let a = pis(args);
                let w = pfs(res);
                dev.check(&what, pairhmm::match_to_match_prob(a[0], a[1]), w[0], 1e-15);
                dev.check(&what, pairhmm::match_to_match_prob_log10(a[0], a[1]), w[1], 1e-15);
            }
            "qualToTransProbs" => {
                let a = pis(args);
                let w = pfs(res);
                let mut got = pairhmm::qual_to_trans_probs(a[0] as u8, a[1] as u8, a[2] as u8).to_vec();
                got.extend_from_slice(&pairhmm::qual_to_trans_probs_log10(a[0] as u8, a[1] as u8, a[2] as u8));
                dev.check_all(&what, &got, &w, 1e-15);
            }
            "logLikelihoodRatio" => {
                let p: Vec<&str> = args.split(';').collect();
                let n_ref: i32 = p[0].parse().unwrap();
                let quals: Vec<u8> = pis(p[1]).iter().map(|&q| q as u8).collect();
                let rep: i32 = p[2].parse().unwrap();
                let ab = pfs(p[3]);
                let w = pfs(res);
                let got = [
                    sl::log_likelihood_ratio(n_ref, &quals),
                    sl::log_likelihood_ratio_repeat(n_ref, &quals, rep),
                    sl::log_likelihood_ratio_with_prior(n_ref, &quals, rep, Some(mu::BetaDistributionShape::new(ab[0], ab[1]))),
                ];
                dev.check_all(&what, &got, &w, 1e-11);
            }
            "logLikelihoodRatio_const" => {
                let a = pfs(args);
                dev.check(&what, sl::log_likelihood_ratio_constant_error(a[0] as i32, a[1] as i32, a[2]), pf(res), 1e-11)
            }
            _ => panic!("unhandled fixture function {name}"),
        }
    }
    for (k, d) in &devs {
        d.report(k);
    }
    assert!(devs.len() > 60);
}

#[test]
fn somatic_likelihoods_engine() {
    let text = data("somatic.txt");
    let mut dev = Dev::default();
    let mut n = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (na, nr): (usize, usize) = (f[0].parse().unwrap(), f[1].parse().unwrap());
        let rows: Vec<Vec<f64>> = f[2].split(';').map(pfs).collect();
        let m = sl::LogLikelihoodMatrix::from_rows(&rows);
        assert_eq!((m.n_alleles, m.n_reads), (na, nr));
        let prior = pfs(f[3]);
        let weights = pfs(f[4]);
        let tol = 1e-10;
        dev.check_all("alleleFractionsPosterior", &sl::allele_fractions_posterior(&m, &prior, None), &pfs(f[5]), tol);
        dev.check_all("alleleFractionsPosterior(w)", &sl::allele_fractions_posterior(&m, &prior, Some(&weights)), &pfs(f[6]), tol);
        dev.check_all("getEffectiveCounts", &sl::get_effective_counts(&m, &prior, None), &pfs(f[7]), tol);
        dev.check_all("getEffectiveCounts(w)", &sl::get_effective_counts(&m, &prior, Some(&weights)), &pfs(f[8]), tol);
        dev.check("logEvidence", sl::log_evidence(&m, &prior), pf(f[9]), tol);
        n += 1;
    }
    dev.report("SomaticLikelihoodsEngine");
    assert_eq!(n, 300);
}

#[test]
fn double_stream_sum_matches_jdk17() {
    // Kahan summation keeps the low-order parts that naive summation drops
    let v = [1.0, 1e-16, 1e-16, 1e-16, 1e-16, 1e-16, 1e-16, 1e-16, 1e-16];
    assert_eq!(mu::java_double_stream_sum(v.iter().copied()), 1.0000000000000009);
    assert_eq!(mu::sum(&v), 1.0);
    assert_eq!(mu::java_double_stream_sum([f64::INFINITY, 1.0]), f64::INFINITY);
}
