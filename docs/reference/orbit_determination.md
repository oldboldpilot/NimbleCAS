# `nimblecas.orbit_determination` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/orbit_determination/orbit_determination.cppm`, `orbit_determination.cpp`

Initial orbits from three positions or three lines of sight, batch least squares and sequential
filtering, all with two-body dynamics. Depends on [`core`](core.md),
[`astrodynamics`](astrodynamics.md) and [`kalman`](kalman.md).

```cpp
import nimblecas.orbit_determination;   // namespace nimblecas::astro
```

## API

| Function | Result |
| :--- | :--- |
| `gibbs`, `herrick_gibbs` | velocity at the second of three positions (Gibbs: spacing at least 1 degree; Herrick-Gibbs: 1e-6 radian to 5 degrees) |
| `line_of_sight_direction` | unit vector from right ascension and declination |
| `gauss_angles`, `laplace_angles` | every orbit found through three lines of sight |
| `double_r` | one orbit, from guesses of the first and last distances |
| `predicted_observation` | what a direction, range or range-rate observation of a state would read |
| `batch_least_squares` | state at an epoch with its 6 by 6 covariance |
| `orbit_estimate`, `orbit_predict`, `orbit_update` | extended or unscented filter of `nimblecas.kalman` |

## Types

| Name | Meaning |
| :--- | :--- |
| `Observation` | `time`, `kind` (a `Measurement`), `station` and `station_velocity` (used by range-rate), `value`, `value2` (zero except for directions), and `sigma` (for one component; for directions, in radians on the sky). Input to `predicted_observation`. |
| `Sighting` | `time`, `station` (of the observer) and `direction` (towards the object, any length). |
| `Fit` | `state` (at the epoch), `covariance` (for the sigmas given; not rescaled by the residuals), `rms` (of the weighted residuals) and `iterations`. Returned by the fit. |

## Limits

- No perturbations, light time, aberration or refraction.
- An angles-only answer is a two-body orbit that reproduces the three directions to 1e-12 rad. Three
  directions can fit more than one orbit, so `gauss_angles` and `laplace_angles` return every one
  they find, and the caller must choose.
- Three positions must be less than one revolution apart. Given out of time order, they yield the
  velocity of the reverse motion, not an error.
- Laplace's method takes derivatives of the direction, so its arc must be short.
- The covariance is for the sigmas given; it is not rescaled by the residuals.
- A filter's prediction is as linear as its step is short; the process noise is the caller's.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input, coplanar lines of sight, collinear positions, vectors out of a plane, a singular normal matrix |
| `not_implemented` | Gibbs below 1 degree, Herrick-Gibbs below 1e-6 radian or above 5 degrees |
| `not_converged` | no refinement or fit settled |
| `overflow` | a result is not finite |

## Example

From `tests/orbit_determination_tests.cpp`:

```cpp
const std::vector<Row> kRows{
    {-300.0, {5180.8143563992971, 932.71086456274054, 3601.3670513323905}, {-0.068014357255807067, 0.37779098743247586, 0}, -0.50999999698010223, -0.73222606895254672, 3044.5765806673971, -5.2436261127039874},
    {-240.0, {5176.6839199410251, 955.36932406816561, 3601.3670513323905}, {-0.069666638384097229, 0.3774897912187628, 0}, -0.36282376103615999, -0.72347857396954907, 2740.1242008311815, -4.8824968348679878},
    {-180.0, {5172.4543864657271, 978.00949498351315, 3601.3670513323905}, {-0.071317585887202467, 0.37718136873571473, 0}, -0.18987758963698917, -0.70697507629421485, 2461.835933123637, -4.3630288169478408},
    {-120.0, {5168.1258369391626, 1000.630943909055, 3601.3670513323905}, {-0.072967168161112275, 0.37686572588744877, 0}, 0.011596853385421142, -0.67713531282944839, 2220.8224121852636, -3.6305600702172791},
    {-60.0, {5163.6983542225526, 1023.2332378034573, 3601.3670513323905}, {-0.074615353627950728, 0.3765428687163011, 0}, 0.23918570659876151, -0.62708084038327017, 2031.4360379493435, -2.636176260100962},
    {0.0, {5159.1720230709907, 1045.8159439920701, 3601.3670513323905}, {-0.076262110736580846, 0.3762128034027114, 0}, 0.48222168478327099, -0.55191399335704672, 1909.846805618723, -1.3769241288362382},
    {60.0, {5154.5469301318217, 1068.3786301752104, 3601.3670513323905}, {-0.077907407963208719, 0.3758755362651045, 0}, 0.72332820612990145, -0.45414495320905079, 1869.7204821526975, 0.054627588039486863},
    {120.0, {5149.8231639429814, 1090.9208644364364, 3601.3670513323905}, {-0.079551213811986835, 0.37553107375976924, 0}, 0.94581189253051223, -0.34567045335152929, 1916.1993418665484, 1.476251698348189},
    {180.0, {5145.0008149313053, 1113.4422152508171, 3601.3670513323905}, {-0.081193496815617064, 0.37517942248073533, 0}, 1.14039617370321, -0.24171226613260124, 2043.0614450773, 2.71104619138436},
    {240.0, {5140.0799754107929, 1135.9422514931919, 3601.3670513323905}, {-0.082834225535953029, 0.37482058915964656, 0}, 1.3057591447649106, -0.15269340215952681, 2236.074188354853, 3.676568148411469},
    {300.0, {5135.0607395808447, 1158.4205424464244, 3601.3670513323905}, {-0.084473368564601969, 0.37445458066563236, 0}, 1.445152755632868, -0.081961550687139131, 2479.0345898688479, 4.38262311129344}};

struct Row {
    double time;
    Vec3 station;
    Vec3 station_velocity;
    double right_ascension;
    double declination;
    double range;
    double rate;
};

auto observations(std::initializer_list<Measurement> kinds) -> std::vector<Observation> {
    std::vector<Observation> out;
    for (const Row& r : kRows) {
        for (const Measurement kind : kinds) {
            Observation o{.time = r.time, .kind = kind, .station = r.station,
                          .station_velocity = r.station_velocity};
            if (kind == Measurement::direction) {
                o.value = r.right_ascension;
                o.value2 = r.declination;
                o.sigma = 1e-5;
            } else {
                o.value = kind == Measurement::range ? r.range : r.rate;
                o.sigma = kind == Measurement::range ? 0.01 : 1e-5;
            }
            out.push_back(o);
        }
    }
    return out;
}

const auto velocity = gibbs(r1, r2, r3, mu, 1e-6);
const auto orbits = gauss_angles(sightings, mu);            // states at the second time
const auto fit = batch_least_squares(observations, guess, 0.0, mu, 30);
```
