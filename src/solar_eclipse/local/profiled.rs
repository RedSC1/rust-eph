//! Find TLL1 contacts independently of the smooth-disc maximum.

mod scout;
mod shells;

use super::{
    correct_contact, days_from, degrees, norm, shift_days, LocalSolarEclipseContacts, Site,
    SolarEclipseKind, DAY, FAILURE,
};
use crate::lunar_limb::{limb_direction_toward, view_in_rotated_frame};
use crate::{ApparentCorrections, ApparentFrame, Ephemeris, Error, JulianDate, LunarLimbModel};

const COARSE_SECONDS: f64 = 4.0;
const FINE_SECONDS: f64 = 0.1;
const TIME_TOLERANCE: f64 = 0.001;
const PEAK_TOLERANCE: f64 = 0.00001;
const GOLDEN: f64 = 0.618_033_988_749_894_9;
const VERIFY_PEAK_HALF_WIDTH: f64 = 0.006;
const VERIFY_PEAK_SPACING: f64 = 0.00025;
const PHASE_GUARD: f64 = 1e-6;

type Hit = (JulianDate, SolarEclipseKind, LocalSolarEclipseContacts);

#[derive(Clone, Copy)]
struct Sample {
    time: JulianDate,
    value: [f64; 3], // exterior overlap, total clearance, annular clearance
    upper: f64,      // exterior overlap with the largest representable lunar radius
    pa: f64,
}

#[derive(Clone, Copy, Default)]
struct PeakPair {
    first: Option<Sample>,
    second: Option<Sample>,
}

impl PeakPair {
    fn record(&mut self, candidate: Sample, k: usize) {
        let Some(first) = self.first else {
            self.first = Some(candidate);
            return;
        };
        if width(candidate.time, first.time).abs() <= VERIFY_PEAK_HALF_WIDTH {
            if candidate.value[k] > first.value[k] {
                self.first = Some(candidate);
            }
        } else if candidate.value[k] > first.value[k] {
            self.first = Some(candidate);
            self.second = Some(first);
        } else if self.second.is_none_or(|p| candidate.value[k] > p.value[k]) {
            self.second = Some(candidate);
        }
    }

    fn ambiguous(self, winner: Sample, k: usize) -> bool {
        let guard = if k == 0 { 2e-7 } else { 1e-7 };
        self.second.is_some_and(|p| {
            width(p.time, winner.time).abs() > VERIFY_PEAK_HALF_WIDTH
                && winner.value[k] - p.value[k] < guard
        })
    }
}

struct Proposal {
    hit: Hit,
    best: [Sample; 3],
    competition: [PeakPair; 3],
}

#[cfg(test)]
fn sample(
    eph: &mut Ephemeris,
    site: &Site,
    t: JulianDate,
    limb: &LunarLimbModel,
) -> Result<Sample, Error> {
    profiled_sample(eph, site, t, limb, None)
}

fn profiled_sample(
    eph: &mut Ephemeris,
    site: &Site,
    t: JulianDate,
    limb: &LunarLimbModel,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<Sample, Error> {
    let g = super::geometry_with_optics(eph, site, t, corrections)?;
    let distance = norm(g.moon);
    let to_body = eph.lunar_limb_to_body_at(t, ApparentFrame::TrueEquatorOfDate)?;
    let toward = limb_direction_toward(g.moon, g.sun, false)?;
    let radius = |view| {
        let km = limb.radius_m(view)? / 1000.0;
        if !km.is_finite() || km <= 0.0 {
            return Err(Error::InvalidLunarLimbView);
        }
        Ok(degrees(km.atan2(distance)))
    };
    let observer = g.moon.map(|x| -x);
    let near_view = view_in_rotated_frame(to_body, observer, toward)?;
    let near = radius(near_view)?;
    let far = radius(view_in_rotated_frame(
        to_body,
        observer,
        toward.map(|x| -x),
    )?)?;
    let upper = degrees((limb.maximum_representable_radius_m() / 1000.0).atan2(distance));
    Ok(Sample {
        time: t,
        value: [
            (near + g.sr - g.separation) / (2.0 * g.sr),
            near - g.sr - g.separation,
            g.sr - far - g.separation,
        ],
        upper: upper + g.sr - g.separation,
        pa: near_view.position_angle_deg,
    })
}

fn offset(t: JulianDate, seconds: f64) -> Result<JulianDate, Error> {
    shift_days(t, seconds / DAY)
}

fn width(a: JulianDate, b: JulianDate) -> f64 {
    days_from(b, a) * DAY
}

fn grid_time(a: JulianDate, b: JulianDate, i: usize, count: usize) -> Result<JulianDate, Error> {
    if i == count {
        Ok(b)
    } else {
        shift_days(a, days_from(b, a) * i as f64 / count as f64)
    }
}

fn window(
    center: Sample,
    mut at: impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<(Sample, Sample), Error> {
    let mut edge = |dir: f64| {
        let mut inside = center;
        for step in [600., 1200., 2400., 4800., 9600., 19_200., 21_600.] {
            let mut outside = at(offset(center.time, dir * step)?)?;
            if outside.upper > 0.0 {
                inside = outside;
                continue;
            }
            // Only trim when we actually bracket the conservative envelope.
            if inside.upper > 0.0 {
                while width(inside.time, outside.time).abs() > COARSE_SECONDS {
                    let middle = at(shift_days(
                        inside.time,
                        0.5 * days_from(outside.time, inside.time),
                    )?)?;
                    if middle.upper > 0.0 {
                        inside = middle;
                    } else {
                        outside = middle;
                    }
                }
            }
            return Ok(outside);
        }
        Err(FAILURE)
    };
    Ok((edge(-1.0)?, edge(1.0)?))
}

fn keep(best: &mut Sample, candidate: Sample, k: usize) {
    if candidate.value[k] > best.value[k] {
        *best = candidate;
    }
}

fn peak_in(
    mut a: JulianDate,
    mut b: JulianDate,
    best: &mut Sample,
    k: usize,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    competition: Option<&mut PeakPair>,
) -> Result<(), Error> {
    let mut x = at(offset(b, -GOLDEN * width(a, b))?)?;
    let mut y = at(offset(a, GOLDEN * width(a, b))?)?;
    let mut candidate = x;
    keep(&mut candidate, y, k);
    while width(a, b) > PEAK_TOLERANCE {
        if x.value[k] >= y.value[k] {
            b = y.time;
            y = x;
            x = at(offset(b, -GOLDEN * width(a, b))?)?;
            keep(&mut candidate, x, k);
        } else {
            a = x.time;
            x = y;
            y = at(offset(a, GOLDEN * width(a, b))?)?;
            keep(&mut candidate, y, k);
        }
    }
    keep(best, candidate, k);
    if let Some(competition) = competition {
        competition.record(candidate, k);
    }
    Ok(())
}

fn visit_angle_cells<F>(
    a: Sample,
    b: Sample,
    pa_step: f64,
    at: &mut F,
    visit: &mut impl FnMut(Sample, &mut F) -> Result<(), Error>,
) -> Result<(), Error>
where
    F: FnMut(JulianDate) -> Result<Sample, Error>,
{
    let angle = ((b.pa - a.pa + 180.0).rem_euclid(360.0) - 180.0).abs();
    if angle > 0.5 * pa_step && width(a.time, b.time) > 0.00002 {
        let mid = at(grid_time(a.time, b.time, 1, 2)?)?;
        visit_angle_cells(a, mid, pa_step, at, visit)?;
        visit_angle_cells(mid, b, pa_step, at, visit)
    } else {
        visit(b, at)
    }
}

fn is_peak(a: Sample, m: Sample, b: Sample, k: usize) -> bool {
    m.value[k] >= a.value[k]
        && m.value[k] >= b.value[k]
        && (m.value[k] > a.value[k] || m.value[k] > b.value[k])
}

fn refine_candidates(
    a: Sample,
    b: Sample,
    spacing: f64,
    best: &mut Sample,
    k: usize,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    mut competition: Option<&mut PeakPair>,
) -> Result<(), Error> {
    let n = (width(a.time, b.time) / spacing).ceil().max(2.0) as usize;
    let (mut left, mut mid) = (a, at(grid_time(a.time, b.time, 1, n)?)?);
    keep(best, mid, k);
    for i in 2..=n {
        let right = if i == n {
            b
        } else {
            at(grid_time(a.time, b.time, i, n)?)?
        };
        keep(best, right, k);
        if is_peak(left, mid, right, k) {
            peak_in(
                left.time,
                right.time,
                best,
                k,
                at,
                competition.as_deref_mut(),
            )?;
        }
        (left, mid) = (mid, right);
    }
    Ok(())
}

fn contact_pair(
    peak: Sample,
    bounds: (Sample, Sample),
    k: usize,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    polish: bool,
) -> Result<(JulianDate, JulianDate), Error> {
    let mut edge = |limit: Sample| {
        let spacing = if k == 0 { COARSE_SECONDS } else { 0.125 };
        let n = (width(peak.time, limit.time).abs() / spacing).ceil() as usize;
        // Reach the first exterior contact from outside; central contacts
        // bound the particular interval containing their selected peak.
        let (start, end) = if k == 0 { (limit, peak) } else { (peak, limit) };
        let mut previous = start;
        for i in 1..=n {
            let t = grid_time(start.time, end.time, i, n)?;
            let current = if i == n { end } else { at(t)? };
            if (previous.value[k] > 0.0) == (current.value[k] > 0.0) {
                previous = current;
                continue;
            }
            let (inside, outside) = if previous.value[k] > 0.0 {
                (previous, current)
            } else {
                (current, previous)
            };
            return contact_root(inside, outside, k, at, polish);
        }
        Err(FAILURE)
    };
    Ok((edge(bounds.0)?, edge(bounds.1)?))
}

fn contact_root(
    mut inside: Sample,
    mut outside: Sample,
    k: usize,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    polish: bool,
) -> Result<JulianDate, Error> {
    while width(inside.time, outside.time).abs() > TIME_TOLERANCE / 10.0 {
        let m = at(shift_days(
            inside.time,
            0.5 * days_from(outside.time, inside.time),
        )?)?;
        if m.value[k] > 0.0 {
            inside = m;
        } else {
            outside = m;
        }
    }
    let middle = shift_days(inside.time, 0.5 * days_from(outside.time, inside.time))?;
    if !polish {
        return Ok(middle);
    }
    let mut residual = |t| Ok(-at(t)?.value[k]);
    let p = correct_contact(middle, &mut residual)?;
    let (lo, hi) = if inside.time <= outside.time {
        (inside.time, outside.time)
    } else {
        (outside.time, inside.time)
    };
    Ok(p.filter(|&p| lo <= p && p <= hi).unwrap_or(middle))
}

fn search(
    center: JulianDate,
    pa_step: f64,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    scouting: bool,
) -> Result<Option<Proposal>, Error> {
    let center = at(center)?;
    // Fast rejection only far outside the disk (the same guard as the local probe).
    if center.upper < -0.03 {
        return Ok(None);
    }
    let bounds = window(center, &mut *at)?;
    let (a, b) = bounds;
    let n = (width(a.time, b.time) / COARSE_SECONDS).ceil().max(2.0) as usize;
    let mut best = [center; 3];
    let mut competition = [PeakPair::default(); 3];
    let mut prior = a;
    let mut left = a;
    let mut mid = a;
    for i in 1..=n {
        let next = if i == n {
            b
        } else {
            at(grid_time(a.time, b.time, i, n)?)?
        };
        // The TLL1 profile is piecewise in position angle. A fixed time grid
        // can skip whole mountains when the rays pass close to alignment.
        visit_angle_cells(prior, next, pa_step, at, &mut |right, at| {
            for (k, best) in best.iter_mut().enumerate() {
                keep(best, right, k);
                if is_peak(left, mid, right, k) {
                    let rank = if scouting {
                        Some(&mut competition[k])
                    } else {
                        None
                    };
                    if width(left.time, right.time) > 2.0 * FINE_SECONDS {
                        refine_candidates(left, right, FINE_SECONDS, best, k, at, rank)?;
                    } else {
                        peak_in(left.time, right.time, best, k, at, rank)?;
                    }
                }
            }
            (left, mid) = (mid, right);
            Ok(())
        })?;
        prior = next;
    }
    // PA can sweep a cell much faster next to a near-axis alignment.
    let lo = at(offset(center.time, -0.25)?)?;
    let hi = at(offset(center.time, 0.25)?)?;
    for (k, best) in best.iter_mut().enumerate() {
        let rank = if scouting {
            Some(&mut competition[k])
        } else {
            None
        };
        refine_candidates(lo, hi, 0.005, best, k, at, rank)?;
    }
    if best[0].value[0] <= 0.0 {
        return Ok(None);
    }
    // Near exact alignment, the last few milliseconds can contain multiple
    // sharp peaks. Verify the selected maximum on a finer local time grid.
    let lo = at(offset(best[0].time, -0.002)?)?;
    let hi = at(offset(best[0].time, 0.002)?)?;
    refine_candidates(lo, hi, 0.00005, &mut best[0], 0, at, None)?;
    let (c1, c4) = contact_pair(best[0], bounds, 0, at, !scouting)?;
    let (total, annular) = (best[1].value[1] > 0.0, best[2].value[2] > 0.0);
    let kind = match (total, annular) {
        (true, true) => SolarEclipseKind::Hybrid,
        (true, false) => SolarEclipseKind::Total,
        (false, true) => SolarEclipseKind::Annular,
        _ => SolarEclipseKind::Partial,
    };
    let (c2, c3) = if total || annular {
        let k = if total && (!annular || best[1].value[1] >= best[2].value[2]) {
            1
        } else {
            2
        };
        let (a, b) = contact_pair(best[k], bounds, k, at, !scouting)?;
        (Some(a), Some(b))
    } else {
        (None, None)
    };
    Ok(Some(Proposal {
        hit: (
            best[0].time,
            kind,
            LocalSolarEclipseContacts { c1, c2, c3, c4 },
        ),
        best,
        competition,
    }))
}

fn verify(
    mut proposal: Proposal,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<Option<Hit>, Error> {
    let best = proposal.best;
    for k in 0..3 {
        if (k == 0 || best[k].value[k] > 0.0) && proposal.competition[k].ambiguous(best[k], k) {
            return Ok(None);
        }
    }
    let seed = best[0].time;
    let mut peak = at(seed)?;
    let lo = at(offset(seed, -VERIFY_PEAK_HALF_WIDTH)?)?;
    let hi = at(offset(seed, VERIFY_PEAK_HALF_WIDTH)?)?;
    refine_candidates(lo, hi, VERIFY_PEAK_SPACING, &mut peak, 0, at, None)?;
    if peak.value[0] <= PHASE_GUARD || peak.value[0] <= lo.value[0].max(hi.value[0]) {
        return Ok(None);
    }
    let mut central = [0.; 2];
    for k in 1..=2 {
        let check = at(best[k].time)?.value[k];
        if check.abs() < PHASE_GUARD || (check > 0.0) != (best[k].value[k] > 0.0) {
            return Ok(None);
        }
        central[k - 1] = check;
    }
    let (total, annular) = (central[0] > 0.0, central[1] > 0.0);
    if total && annular && (central[0] >= central[1]) != (best[1].value[1] >= best[2].value[2]) {
        return Ok(None);
    }
    let inner = if total && (!annular || central[0] >= central[1]) {
        1
    } else {
        2
    };
    proposal.hit.0 = peak.time;
    verify_contacts(proposal.hit, inner, at)
}

fn verify_contacts(
    mut hit: Hit,
    inner: usize,
    at: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<Option<Hit>, Error> {
    let mut finish = |guess, lane: usize, entering| {
        for h in [0.00025, 0.001, 0.004, 0.016, 0.064] {
            let a = at(offset(guess, -h)?)?;
            let b = at(offset(guess, h)?)?;
            let (inside, outside) = if entering { (b, a) } else { (a, b) };
            if inside.value[lane] > 0.0 && outside.value[lane] <= 0.0 {
                return contact_root(inside, outside, lane, at, true).map(Some);
            }
        }
        Ok(None)
    };
    let (peak, _, c) = &mut hit;
    let Some(c1) = finish(c.c1, 0, true)? else {
        return Ok(None);
    };
    let Some(c4) = finish(c.c4, 0, false)? else {
        return Ok(None);
    };
    if !(c1 < *peak && *peak < c4) {
        return Ok(None);
    }
    c.c1 = c1;
    c.c4 = c4;
    if let Some((c2, c3)) = c.c2.zip(c.c3) {
        let Some(c2) = finish(c2, inner, true)? else {
            return Ok(None);
        };
        let Some(c3) = finish(c3, inner, false)? else {
            return Ok(None);
        };
        if !(c1 < c2 && c2 < c3 && c3 < c4) {
            return Ok(None);
        }
        c.c2 = Some(c2);
        c.c3 = Some(c3);
    }
    Ok(Some(hit))
}

fn with_spherical_maximum(mut hit: Hit, center: JulianDate) -> Hit {
    if hit.2.c1 < center && center < hit.2.c4 {
        hit.0 = center;
    }
    hit
}

pub(super) fn solve(
    eph: &mut Ephemeris,
    site: &Site,
    center: JulianDate,
    limb: &LunarLimbModel,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<Option<Hit>, Error> {
    let pa_step = limb.position_angle_step_deg();
    let exact = |eph: &mut Ephemeris, tt| profiled_sample(eph, site, tt, limb, corrections);
    if eph.eclipse_scout_supports_corrections(corrections) && scout::can_scout(eph, center) {
        let mut grid = scout::Grid::new(center, corrections);
        if scout::can_scout_shells(eph, center) {
            if let Ok(Some((hit, lane))) = shells::propose(eph, site, limb, center, &mut grid) {
                if let Ok(Some(hit)) = verify_contacts(hit, lane, &mut |tt| exact(eph, tt)) {
                    return Ok(Some(hit));
                }
            }
        }
        if let Ok(Some(proposal)) = search(
            center,
            pa_step,
            &mut |tt| grid.sample(eph, site, tt, limb),
            true,
        ) {
            if let Ok(Some(hit)) = verify(proposal, &mut |tt| exact(eph, tt)) {
                return Ok(Some(with_spherical_maximum(hit, center)));
            }
        }
    }
    // The same configured source and TLL1 model, only without interpolation.
    // The exact search, not a speculative sample, decides coverage errors.
    search(center, pa_step, &mut |tt| exact(eph, tt), false)
        .map(|hit| hit.map(|x| with_spherical_maximum(x.hit, center)))
}

#[cfg(test)]
mod tests {
    use super::super::geometry;
    use super::*;
    use crate::{
        GeodeticObserver, JplRelease, LocalEclipseVisibility, LocalSolarEclipseSearchMatch,
    };
    use std::path::PathBuf;

    #[test]
    fn separate_close_peaks_are_ambiguous() {
        let time = JulianDate::from_jd(2_460_409.0).unwrap();
        let hit = |seconds, value| Sample {
            time: offset(time, seconds).unwrap(),
            value: [value, 0., 0.],
            upper: 0.,
            pa: 0.,
        };
        let a = hit(0., 0.5);
        let mut peaks = PeakPair::default();
        peaks.record(a, 0);
        peaks.record(hit(0.001, 0.5 - 1e-8), 0);
        assert!(!peaks.ambiguous(a, 0));
        peaks.record(hit(0.1, 0.5 - 1e-8), 0);
        assert!(peaks.ambiguous(a, 0));
    }

    #[test]
    #[ignore = "requires the DE441 OPM2 shard and Kaguya TLL1"]
    fn checked_scout_matches_exact_peak_and_roots() {
        let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
        let path = PathBuf::from(std::env::var_os("TLL1_PATH").unwrap());
        let mut eph = Ephemeris::load_opm2_parts(
            ["sun", "emb", "moon"].map(|body| shard.join(format!("{body}.opm2"))),
            JplRelease::De441,
        )
        .unwrap();
        let model = LunarLimbModel::load_tll1(path).unwrap();
        let site = Site::new(GeodeticObserver::wgs84(
            (-96.797_f64).to_radians(),
            32.7767_f64.to_radians(),
            131.,
        ))
        .unwrap();
        let seed = JulianDate::from_jd(2_460_409.279).unwrap();
        let center = super::super::refine_maximum(seed, |tt| {
            Ok(geometry(&mut eph, &site, tt)?.overlap_magnitude())
        })
        .unwrap();
        assert!(scout::can_scout(&mut eph, center));
        let step = model.position_angle_step_deg();
        let mut grid = scout::Grid::new(center, None);
        let proposal = search(
            center,
            step,
            &mut |tt| grid.sample(&mut eph, &site, tt, &model),
            true,
        )
        .unwrap()
        .unwrap();
        assert!(scout::can_scout_shells(&mut eph, center));
        let (shell, lane) = shells::propose(&mut eph, &site, &model, center, &mut grid)
            .unwrap()
            .expect("Dallas must take the short contact-window path");
        let mut exact = |tt| sample(&mut eph, &site, tt, &model);
        let (shell_peak, shell_kind, s) =
            verify_contacts(shell, lane, &mut exact).unwrap().unwrap();
        assert_eq!(shell_peak, center);
        let (fast_peak, kind, c) = verify(proposal, &mut exact)
            .unwrap()
            .expect("Dallas must take the checked fast path");
        let (ref_peak, ref_kind, r) = search(center, step, &mut exact, false)
            .unwrap()
            .unwrap()
            .hit;
        assert_eq!(kind, ref_kind);
        assert_eq!(shell_kind, ref_kind);
        assert!(width(ref_peak, fast_peak).abs() < 0.001);
        for (t, reference) in [c.c1, c.c2.unwrap(), c.c3.unwrap(), c.c4].into_iter().zip([
            r.c1,
            r.c2.unwrap(),
            r.c3.unwrap(),
            r.c4,
        ]) {
            assert!(width(reference, t).abs() < 0.0001);
        }
        for (t, reference) in [s.c1, s.c2.unwrap(), s.c3.unwrap(), s.c4].into_iter().zip([
            r.c1,
            r.c2.unwrap(),
            r.c3.unwrap(),
            r.c4,
        ]) {
            assert!(width(reference, t).abs() < 0.0001);
        }
    }

    #[test]
    #[ignore = "requires the DE441 OPM2 shard and Kaguya TLL1"]
    fn grazing_events_find_the_peak_and_a_real_central_interval() {
        let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
        let path = PathBuf::from(std::env::var_os("TLL1_PATH").unwrap());
        let mut eph = Ephemeris::load_opm2_parts(
            ["sun", "emb", "moon"].map(|body| shard.join(format!("{body}.opm2"))),
            JplRelease::De441,
        )
        .unwrap();
        let model = LunarLimbModel::load_tll1(path).unwrap();
        for (jd, lon, lat, kind) in [
            (
                2_456_600.03,
                1.890748209487_f64,
                43.433276516731_f64,
                SolarEclipseKind::Partial,
            ),
            (
                2_460_054.68,
                125.612050761211,
                -9.422328859377,
                SolarEclipseKind::Total,
            ),
        ] {
            let seed = JulianDate::from_jd(jd).unwrap();
            let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 0.0);
            let site = Site::new(observer).unwrap();
            let event = eph
                .solve_local_solar_eclipse_tt_with_limb(seed, observer, &model)
                .unwrap()
                .unwrap();
            assert_eq!(event.kind, kind);
            let ranged = match eph
                .search_next_local_solar_eclipse_tt_with_limb(
                    offset(seed, -600.0).unwrap(),
                    offset(seed, 600.0).unwrap(),
                    observer,
                    LocalEclipseVisibility::IncludeInvisible.into(),
                    &model,
                )
                .unwrap()
                .unwrap()
            {
                LocalSolarEclipseSearchMatch::Visible(result) => result.geometric,
                LocalSolarEclipseSearchMatch::Invisible(event) => event,
            };
            assert_eq!(ranged.kind, event.kind);
            assert!(width(ranged.maximum, event.maximum).abs() < 0.001);
            let smooth = eph.solve_local_solar_eclipse_tt(seed, observer).unwrap();
            let center = super::super::refine_maximum(seed, |tt| {
                Ok(geometry(&mut eph, &site, tt)?.overlap_magnitude())
            })
            .unwrap();
            let reference = search(
                center,
                model.position_angle_step_deg(),
                &mut |tt| sample(&mut eph, &site, tt, &model),
                false,
            )
            .unwrap()
            .unwrap()
            .hit;
            if let Some(smooth) =
                smooth.filter(|s| event.contacts.c1 < s.maximum && s.maximum < event.contacts.c4)
            {
                assert_eq!(event.maximum, smooth.maximum);
            } else if !(event.contacts.c1 < center && center < event.contacts.c4) {
                assert!(width(reference.0, event.maximum).abs() < 0.001);
            }
            // Audit the exact profile peak, not the reported spherical maximum.
            let score = sample(&mut eph, &site, reference.0, &model).unwrap().value[0];
            for i in -2500..=2500 {
                let t = offset(reference.0, f64::from(i) * 0.05).unwrap();
                let trial = sample(&mut eph, &site, t, &model).unwrap().value[0];
                assert!(score + 1e-9 >= trial, "missed a better peak at {t:?}");
            }
            if kind == SolarEclipseKind::Total {
                let (c2, c3) = event.contacts.c2.zip(event.contacts.c3).unwrap();
                assert!(width(c2, c3) < 2.0);
                for i in 1..100 {
                    let t = grid_time(c2, c3, i, 100).unwrap();
                    assert!(sample(&mut eph, &site, t, &model).unwrap().value[1] > 0.0);
                }
            }
        }
    }
}
