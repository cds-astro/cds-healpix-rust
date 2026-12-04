//! Module containing spherical geometry structures and methods like 3D vectors,
//! polygon or cone on the unit sphere...

pub(super) mod cone;
pub mod coo3d; // made public for polygon query et webasembly
pub(super) mod elliptical_cone;
pub mod frame;
pub(super) mod proj;
pub(super) mod zone;

use super::TWICE_PI;
use crate::Customf64;

use self::coo3d::{cross_product, dot_product, Coo3D, LonLat, LonLatT, UnitVect3, Vec3, Vect3};
//use crate::special_points_finder;
use std::f64::consts::PI;

trait ContainsSouthPoleComputer {
  fn contains_south_pole(&self, polygon: &Polygon) -> bool;
}

/// We explicitly tell that the south pole is inside the polygon.
struct ProvidedTrue;
impl ContainsSouthPoleComputer for ProvidedTrue {
  #[inline]
  fn contains_south_pole(&self, _polygon: &Polygon) -> bool {
    true
  }
}

/// We explicitly tell that the south pole is NOT inside the polygon.
struct ProvidedFalse;
impl ContainsSouthPoleComputer for ProvidedFalse {
  #[inline]
  fn contains_south_pole(&self, _polygon: &Polygon) -> bool {
    false
  }
}
/// Consider the south pole to be inside the polygon only if both poles are in different polygon
/// area (i.e. one in the polygon, one in its complementary) and the gravity center of the polygon
/// vertices is in the south hemisphere.
struct Basic;
impl ContainsSouthPoleComputer for Basic {
  fn contains_south_pole(&self, polygon: &Polygon) -> bool {
    let mut gravity_center_z = 0.0_f64;
    let mut sum_delta_lon = 0.0_f64;
    let mut j = polygon.vertices.len() - 1;
    let to = j; // variable defined to remove a clippy warning
    for i in 0..=to {
      let delta_lon = polygon.vertices[i].lon() - polygon.vertices[j].lon();
      let abs_delta_lon = delta_lon.abs();
      if abs_delta_lon <= PI {
        sum_delta_lon += delta_lon;
      } else if delta_lon > 0.0 {
        sum_delta_lon -= TWICE_PI - abs_delta_lon;
      } else {
        sum_delta_lon += TWICE_PI - abs_delta_lon;
      }
      gravity_center_z += polygon.vertices[i].z();
      j = i;
    }
    sum_delta_lon.abs() > PI // Both poles in both the polygon and its complementary
      && gravity_center_z < 0.0 // Polygon vertices gravity center in south hemisphere
  }
}

static PROVIDED_TRUE: ProvidedTrue = ProvidedTrue;
static PROVIDED_FALSE: ProvidedFalse = ProvidedFalse;
static BASIC: Basic = Basic;
// Gravity center of the 3 first vertices?

pub enum ContainsSouthPoleMethod {
  Default,
  DefaultComplement,
  ContainsSouthPole,
  DoNotContainsSouthPole,
  ControlPointIn(Coo3D),
  ControlPointOut(Coo3D),
  // Opposite of the gravity center out of the polygon?
}

impl ContainsSouthPoleComputer for ContainsSouthPoleMethod {
  fn contains_south_pole(&self, polygon: &Polygon) -> bool {
    match self {
      ContainsSouthPoleMethod::Default => BASIC.contains_south_pole(polygon),
      ContainsSouthPoleMethod::DefaultComplement => !BASIC.contains_south_pole(polygon),
      ContainsSouthPoleMethod::ContainsSouthPole => PROVIDED_TRUE.contains_south_pole(polygon),
      ContainsSouthPoleMethod::DoNotContainsSouthPole => {
        PROVIDED_FALSE.contains_south_pole(polygon)
      }
      ContainsSouthPoleMethod::ControlPointIn(control_point) => {
        if polygon.contains(control_point) {
          polygon.contains_south_pole
        } else {
          !polygon.contains_south_pole
        }
      }
      ContainsSouthPoleMethod::ControlPointOut(control_point) => {
        if polygon.contains(control_point) {
          !polygon.contains_south_pole
        } else {
          polygon.contains_south_pole
        }
      }
    }
  }
}

pub struct Polygon {
  vertices: Box<[Coo3D]>,
  cross_products: Box<[Vect3]>,
  contains_south_pole: bool,
}

impl Polygon {
  pub fn new(vertices: Box<[LonLat]>) -> Polygon {
    Polygon::new_custom(vertices, &ContainsSouthPoleMethod::Default)
  }

  pub fn new_custom_vec3(vertices: Box<[Coo3D]>, method: &ContainsSouthPoleMethod) -> Polygon {
    let cross_products: Box<[Vect3]> = compute_cross_products(&vertices);
    let mut polygon = Polygon {
      vertices,
      cross_products,
      contains_south_pole: false,
    };
    polygon.contains_south_pole = method.contains_south_pole(&polygon);
    polygon
  }

  pub fn new_custom(vertices: Box<[LonLat]>, method: &ContainsSouthPoleMethod) -> Polygon {
    let vertices: Box<[Coo3D]> = lonlat2coo3d(&vertices);
    Self::new_custom_vec3(vertices, method)
  }

  /// Control point must be in the polygon.
  /// We typically use the gravity center.
  pub fn must_contain(&mut self, control_point: &UnitVect3) {
    if !self.contains(&Coo3D::from_ref(control_point)) {
      self.contains_south_pole = !self.contains_south_pole;
    }
  }

  #[inline]
  pub fn vertices(&self) -> &[Coo3D] {
    &self.vertices
  }

  /// Returns `true` if the polygon contain the point of given coordinates `coo`.
  #[inline]
  pub fn contains(&self, coo: &Coo3D) -> bool {
    self.contains_south_pole ^ self.odd_num_intersect_going_south(coo)
  }

  /// Returns the first intersection between (an edge of) the polygon and the great circle arc
  /// defined by the two given points (we consider the arc having a length < PI)
  pub fn intersect_great_circle_arc(&self, a: &Coo3D, b: &Coo3D) -> Option<UnitVect3> {
    // Ensure a < b in longitude
    let mut a = a;
    let mut b = b;
    if a.lon() > b.lon() {
      std::mem::swap(&mut a, &mut b);
    }

    let mut left = self.vertices.last().unwrap();
    for (right, cross_prod) in self.vertices.iter().zip(self.cross_products.iter()) {
      // Ensures pA < pB in longitude
      let mut pa = left;
      let mut pb = right;
      if pa.lon() > pb.lon() {
        std::mem::swap(&mut pa, &mut pb);
      }
      if great_circle_arcs_are_overlapping_in_lon(a, b, pa, pb) {
        let ua = dot_product(a, cross_prod);
        let ub = dot_product(b, cross_prod);
        if polygon_edge_intersects_great_circle(ua, ub) {
          if let Some(intersect) = intersect_point_in_polygon_great_circle_arc(a, b, pa, pb, ua, ub)
          {
            return Some(intersect);
          }
        }
      }
      left = right
    }
    None
  }

  /// Returns all the intersections of a the polygon with a great circle arc
  pub fn intersect_great_circle_arc_all(&self, a: &Coo3D, b: &Coo3D) -> Vec<UnitVect3> {
    // Ensure a < b in longitude
    let mut vertices = vec![];
    let mut a = a;
    let mut b = b;
    if a.lon() > b.lon() {
      std::mem::swap(&mut a, &mut b);
    }

    let mut left = self.vertices.last().unwrap();
    for (right, cross_prod) in self.vertices.iter().zip(self.cross_products.iter()) {
      // Ensures pA < pB in longitude
      let mut pa = left;
      let mut pb = right;
      if pa.lon() > pb.lon() {
        std::mem::swap(&mut pa, &mut pb);
      }
      if great_circle_arcs_are_overlapping_in_lon(a, b, pa, pb) {
        let ua = dot_product(a, cross_prod);
        let ub = dot_product(b, cross_prod);
        if polygon_edge_intersects_great_circle(ua, ub) {
          if let Some(intersect) = intersect_point_in_polygon_great_circle_arc(a, b, pa, pb, ua, ub)
          {
            vertices.push(intersect);
          }
        }
      }
      left = right
    }
    vertices
  }

  /// Returns all the intersections between this polygon edges and the great circle of given normal `n`.
  pub fn intersect_great_circle_all(&self, n: &UnitVect3) -> Vec<UnitVect3> {
    // Ensure a < b in longitude
    let mut vertices = vec![];

    let mut left = self.vertices.last().unwrap();
    for (right, cross_prod) in self.vertices.iter().zip(self.cross_products.iter()) {
      // Ensures pA < pB in longitude
      let pa = left;
      let pb = right;
      let papb = dot_product(pa, pb);

      let i = cross_product(cross_prod, n).normalized();

      // Check if the intersection i belongs to the edge,
      // else check if the intersection of the opposite of i belongs to the edge,
      if is_on_great_circle_arc(pa, pb, papb, &i) {
        vertices.push(i);
      } else if is_on_great_circle_arc(pa, pb, papb, &i.opposite()) {
        vertices.push(i.opposite());
      }

      left = right
    }

    vertices
  }

  /// Returns `true` if an edge of the polygon intersects the great-circle arc defined by the
  /// two given points (we consider the arc having a length < PI).
  pub fn is_intersecting_great_circle_arc(&self, a: &Coo3D, b: &Coo3D) -> bool {
    self.intersect_great_circle_arc(a, b).is_some()
  }

  /*
  /// Returns the first intersection of a small-circle with the polygon
  pub fn intersect_parallel(&self, lat: f64) -> Option<UnitVect3> {
    // Get the z coordinates from the latitude
    let z = lat.sin();
    let mut left = self.vertices.last().unwrap();
    for right in self.vertices.iter() {
      // Ensures pA < pB in longitude
      let mut pa = left;
      let mut pb = right;
      if pa.lon() > pb.lon() {
        std::mem::swap(&mut pa, &mut pb);
      }
      if let Some(intersect) = special_points_finder::intersect_parallel(pa, pb, z) {
        return Some(intersect);
      }
      left = right
    }
    None
  }
  */

  /// Returns the coordinate of the intersection from an edge of the polygon
  /// with a parallel defined by a latitude (this may suffer from numerical precision at poles
  /// for polygon of size < 0.1 arcsec).
  /// Returns `None` if no intersection has been found
  ///
  /// This code relies on the resolution of the following system:
  /// * N.I   = 0         (i)   (The intersection I lies on the great circle of normal N)
  /// * ||I|| = 1         (ii)  (I lies on the unit sphere)
  /// * I_z   = sin(lat)  (iii) (I lies on the given parallel)
  ///
  /// Knowing Iz (cf the third equation), we end up finding Ix and Iy thanks to (i) and (ii)
  pub fn intersect_parallel(&self, lat: f64) -> Option<UnitVect3> {
    let (lat_sin, lat_cos) = lat.sin_cos();
    let z = lat_sin;
    let z2 = z.pow2();

    let mut left = self.vertices.last().unwrap();
    for (right, cross_prod) in self.vertices.iter().zip(self.cross_products.iter()) {
      // Ensures pA < pB in latitude
      let mut pa = left;
      let mut pb = right;
      if pa.lat() > pb.lat() {
        std::mem::swap(&mut pa, &mut pb);
      }

      // Discard great arc circles that do not overlap the given latitude
      if (pa.lat()..pb.lat()).contains(&lat) {
        let n = &cross_prod;

        // Case A: Nx != 0
        if n.x() != 0.0 {
          let xn2 = n.x().pow2();
          let yn2 = n.y().pow2();
          let zn2 = n.z().pow2();

          let a = (yn2 / xn2) + 1.0;
          let two_a = a.twice();

          let b = 2.0 * n.y() * n.z() * z / xn2;
          let c = (zn2 * z2 / xn2) - lat_cos.pow2();

          // Iy is a 2nd degree polynomia
          let delta = b * b - 2.0 * two_a * c;

          // Case A.1: there are 2 solutions for Iy
          if delta > 0.0 {
            // Case A.1.a: first solution
            let delta_root_sq = delta.sqrt();
            let y1 = (-b - delta_root_sq) / two_a;
            let x = -(n.y() * y1 + n.z() * z) / n.x();

            let p1 = UnitVect3::new_unsafe(x, y1, z);

            // If it lies on the great circle arc defined by pa and pb, this is the "good one" to return
            if dot_product(&cross_product(&p1, pa), &cross_product(&p1, pb)) < 0.0 {
              return Some(p1);
            } else {
              // Otherwise return the other one
              let y2 = (-b + delta_root_sq) / two_a;
              let x = -(n.y() * y2 + n.z() * z) / n.x();

              return Some(UnitVect3::new_unsafe(x, y2, z));
            }
          // Case A.2: there are one solution
          } else if delta == 0.0 {
            let y = -b / two_a;
            let x = -(n.y() * y + n.z() * z) / n.x();
            return Some(UnitVect3::new_unsafe(x, y, z));
          } else {
            // No real solutions
            return None;
          }
        // Case B: Nx == 0
        } else {
          // Case B.1: Ny = 0
          if n.y() == 0.0 {
            // Case B.1.a: N is pointing towards ez. Only the great circle of lat = 0 can fall in that case.
            // Therefore a solution can only be found if pa and pb lies on the equator too (lat = 0)
            if z == 0.0 && z == pa.z() {
              return Some(UnitVect3::new_unsafe(pa.x(), pa.y(), pa.z()));
            } else {
              return None;
            }
          // Case B.2: Ny != 0
          } else {
            let yn2 = n.y().pow2();
            let zn2 = n.z().pow2();

            let (x, y) = ((lat_cos.pow2() - zn2 * z2 / yn2).sqrt(), -n.z() * z / n.y());

            let p = UnitVect3::new_unsafe(x, y, z);
            if dot_product(&cross_product(&p, pa), &cross_product(&p, pb)) < 0.0 {
              return Some(p);
            } else {
              return Some(UnitVect3::new_unsafe(-x, y, z));
            }
          }
        }
      }

      left = right;
    }
    None
  }

  /// Returns all the intersecting vertices of the polygon with a small-circle
  pub fn intersect_parallel_all(&self, lat: f64) -> Vec<UnitVect3> {
    let (lat_sin, lat_cos) = lat.sin_cos();
    let z = lat_sin;
    let z2 = z.pow2();

    let mut vertices = vec![];

    let mut left = self.vertices.last().unwrap();
    for (right, cross_prod) in self.vertices.iter().zip(self.cross_products.iter()) {
      // Ensures pA < pB in latitude
      let mut pa = left;
      let mut pb = right;
      if pa.lat() > pb.lat() {
        std::mem::swap(&mut pa, &mut pb);
      }

      // Discard great arc circles that do not overlap the given latitude
      if (pa.lat()..pb.lat()).contains(&lat) {
        let n = &cross_prod;

        // Case A: Nx != 0
        if n.x() != 0.0 {
          let xn2 = n.x().pow2();
          let yn2 = n.y().pow2();
          let zn2 = n.z().pow2();

          let a = (yn2 / xn2) + 1.0;
          let two_a = a.twice();

          let b = 2.0 * n.y() * n.z() * z / xn2;
          let c = (zn2 * z2 / xn2) - lat_cos.pow2();

          // Iy is a 2nd degree polynomia
          let delta = b * b - 2.0 * two_a * c;

          // Case A.1: there are 2 solutions for Iy
          if delta > 0.0 {
            // Case A.1.a: first solution
            let delta_root_sq = delta.sqrt();
            let y1 = (-b - delta_root_sq) / two_a;
            let x = -(n.y() * y1 + n.z() * z) / n.x();

            let p1 = UnitVect3::new_unsafe(x, y1, z);

            // If it lies on the great circle arc defined by pa and pb, this is the "good one" to return
            if dot_product(&cross_product(&p1, pa), &cross_product(&p1, pb)) < 0.0 {
              vertices.push(p1);
            } else {
              // Otherwise return the other one
              let y2 = (-b + delta_root_sq) / two_a;
              let x = -(n.y() * y2 + n.z() * z) / n.x();

              vertices.push(UnitVect3::new_unsafe(x, y2, z));
            }
          // Case A.2: there are one solution
          } else if delta == 0.0 {
            let y = -b / two_a;
            let x = -(n.y() * y + n.z() * z) / n.x();
            vertices.push(UnitVect3::new_unsafe(x, y, z));
          }
        // Case B: Nx == 0
        } else {
          // Case B.1: Ny = 0
          if n.y() == 0.0 {
            // Case B.1.a: N is pointing towards ez. Only the great circle of lat = 0 can fall in that case.
            // Therefore a solution can only be found if pa and pb lies on the equator too (lat = 0)
            if z == 0.0 && z == pa.z() {
              vertices.push(UnitVect3::new_unsafe(pa.x(), pa.y(), pa.z()));
            }
          // Case B.2: Ny != 0
          } else {
            let yn2 = n.y().pow2();
            let zn2 = n.z().pow2();

            let (x, y) = ((lat_cos.pow2() - zn2 * z2 / yn2).sqrt(), -n.z() * z / n.y());

            let p = UnitVect3::new_unsafe(x, y, z);
            if dot_product(&cross_product(&p, pa), &cross_product(&p, pb)) < 0.0 {
              vertices.push(p);
            } else {
              vertices.push(UnitVect3::new_unsafe(-x, y, z));
            }
          }
        }
      }

      left = right;
    }
    vertices
  }

  /// Returns `true` if an edge of the polygon intersects the great-circle arc defined by the
  /// two given points (we consider the arc having a length < PI).
  pub fn is_intersecting_parallel(&self, lat: f64) -> bool {
    self.intersect_parallel(lat).is_some()
  }

  #[inline]
  fn odd_num_intersect_going_south(&self, coo: &Coo3D) -> bool {
    let mut c = false;
    let n_vertices = self.vertices.len();
    let mut left = &self.vertices[n_vertices - 1];
    for i in 0..n_vertices {
      let right = &self.vertices[i];
      if is_in_lon_range(coo, left, right) && cross_plane_going_south(coo, &self.cross_products[i])
      {
        c = !c;
      }
      left = right;
    }
    c
  }
}

#[inline]
fn lonlat2coo3d(vertices: &[LonLat]) -> Box<[Coo3D]> {
  vertices
    .iter()
    .map(|lonlat| Coo3D::from_sph_coo(lonlat.lon, lonlat.lat))
    .collect::<Vec<Coo3D>>()
    .into_boxed_slice()
}

#[inline]
fn compute_cross_products(vertices: &[Coo3D]) -> Box<[Vect3]> {
  let mut i = vertices.len() - 1;
  let cross_products: Vec<Vect3> = (0..=i)
    .map(|j| {
      let v1 = vertices.get(i).unwrap();
      let v2 = vertices.get(j).unwrap();
      i = j;
      cross_product(v1, v2)
    })
    .map(|v| if v.z() < 0.0 { v.opposite() } else { v })
    .collect();
  cross_products.into_boxed_slice()
}

/// Returns `true` if the given point `p` longitude is between the given vertices `v1` and `v2`
/// longitude range.
#[inline]
fn is_in_lon_range<T1, T2, T3>(coo: &T1, v1: &T2, v2: &T3) -> bool
where
  T1: LonLatT,
  T2: LonLatT,
  T3: LonLatT,
{
  // First version of the code:
  //   ((v2.lon() - v1.lon()).abs() > PI) != ((v2.lon() > coo.lon()) != (v1.lon() > coo.lon()))
  //
  // Lets note
  //   - lonA = v1.lon()
  //   - lonB = v2.lon()
  //   - lon0 = coo.lon()
  // When (lonB - lonA).abs() <= PI
  //   => lonB > lon0 != lonA > lon0  like in PNPOLY
  //   A    B    lonA <= lon0 && lon0 < lonB
  // --[++++[--
  //   B    A    lonB <= lon0 && lon0 < lonA
  //
  // But when (lonB - lonA).abs() > PI, then the test should be
  //  =>   lonA >= lon0 == lonB >= lon0
  // <=> !(lonA >= lon0 != lonB >= lon0)
  //    A  |  B    (lon0 < lonB) || (lonA <= lon0)
  //  --[++|++[--
  //    B  |  A    (lon0 < lonA) || (lonB <= lon0)
  //
  // Instead of lonA > lon0 == lonB > lon0,
  //     i.e. !(lonA > lon0 != lonB > lon0).
  //    A  |  B    (lon0 <= lonB) || (lonA < lon0)
  //  --]++|++]--
  //    B  |  A    (lon0 <= lonA) || (lonB < lon0)
  //
  // So the previous code was bugged in this very specific case:
  // - `lon0` has the same value as a vertex being part of:
  //   - one segment that do not cross RA=0
  //   - plus one segment crossing RA=0.
  //   - the point have an odd number of intersections with the polygon
  //     (since it will be counted 0 or 2 times instead of 1).
  let dlon = v2.lon() - v1.lon();
  if dlon < 0.0 {
    (dlon >= -PI) == (v2.lon() <= coo.lon() && coo.lon() < v1.lon())
  } else {
    (dlon <= PI) == (v1.lon() <= coo.lon() && coo.lon() < v2.lon())
  }
}

/// Returns `true` if the two given great_circle arcs have their longitudes ranges which overlaps.
/// # WARNING:
/// We **MUST** have:
/// * `pa.lon() <= pb.lon()`
/// * `a.lon() <= b.lon()`
fn great_circle_arcs_are_overlapping_in_lon(a: &Coo3D, b: &Coo3D, pa: &Coo3D, pb: &Coo3D) -> bool {
  debug_assert!(a.lon() <= b.lon());
  debug_assert!(pa.lon() <= pb.lon());
  match (b.lon() - a.lon() < PI, pb.lon() - pa.lon() <= PI) {
    (true, true) => pb.lon() >= a.lon() && pa.lon() <= b.lon(), //  a - b  AND  pa - pb
    (true, false) => pb.lon() <= b.lon() || pa.lon() >= a.lon(), //  a - b  AND pb -|- pa
    (false, true) => pb.lon() >= b.lon() || pa.lon() <= a.lon(), // b -|- a AND  pa - pb
    (false, false) => true,                                     // b -|- a AND pb -|- pa
  }
  /* Test if their is a perf differenc (should be neglectable!!)
  if b.lon() - a.lon() < PI {
    if pb.lon() - pa.lon() <= PI {
      a.lon() <= pb.lon() && b.lon() >= pa.lon()
    } else {
      pb.lon() <= b.lon() || pa.lon() >= a.lon()
    }
  } else {
    (pb.lon() - pa.lon() > PI) || pb.lon() >= b.lon() || pa.lon() <= a.lon()
  }*/
}

/// Returns `true` if the line at constant `(x, y)` and decreasing `z` going from the given point
/// toward south intersect the plane of given normal vector. The normal vector must have a positive
/// z coordinate (=> must be in the north hemisphere)
#[inline]
fn cross_plane_going_south<T1, T2>(coo: &T1, plane_normal_dir_in_north_hemisphere: &T2) -> bool
where
  T1: Vec3,
  T2: Vec3,
{
  dot_product(coo, plane_normal_dir_in_north_hemisphere) > 0.0
}

/// Tells if the great-circle arc from vector a to vector b intersects the plane of the
/// great circle defined by its normal vector N.
/// # Inputs:
/// - `a_dot_edge_normal` the dot product of vector a with the great circle normal vector N.
/// - `b_dot_edge_normal` the dot product of vector b with the great circle normal vector N.
/// # Output:
///  - `true` if vectors a and b are in opposite part of the plane having for normal vector vector N.
#[inline]
fn polygon_edge_intersects_great_circle(a_dot_edge_normal: f64, b_dot_edge_normal: f64) -> bool {
  (a_dot_edge_normal > 0.0) != (b_dot_edge_normal > 0.0)
}

/// Tells if the intersection line (i) between the two planes defined by vector a, b and pA, pB
/// respectively is inside the zone `[pA, pB]`.
fn intersect_point_in_polygon_great_circle_arc(
  a: &Coo3D,
  b: &Coo3D,
  pa: &Coo3D,
  pb: &Coo3D,
  a_dot_edge_normal: f64,
  b_dot_edge_normal: f64,
) -> Option<UnitVect3> {
  let mut intersect = normalized_intersect_point(a, b, a_dot_edge_normal, b_dot_edge_normal);
  // The formula gives either the intersection on the arc [a, b] or its opposite vector:
  // keep the one on the arc, then require it to be on the arc [pA, pB]
  if dot_product(a, &intersect) + dot_product(b, &intersect) < 0.0 {
    intersect = intersect.opposite();
  }
  let papb = dot_product(pa, pb);
  if is_on_great_circle_arc(pa, pb, papb, &intersect) {
    Some(intersect)
  } else {
    None
  }
}

/// Tells if the point `p`, on the great circle of the arc `[pA, pB]` (length < PI), is on that arc.
/// `p` is on the arc if it comes after `pA` and before `pB` turning around `pA x pB`, i.e. if
/// `(pA x p).(pA x pB) > 0` and `(p x pB).(pA x pB) > 0`, which expand to the expressions below.
/// Testing `pA.p > pA.pB && pB.p > pA.pB` instead also accepts points of the rest of the great
/// circle when the arc is longer than 120 degrees.
#[inline]
fn is_on_great_circle_arc<T1, T2, T3>(pa: &T1, pb: &T2, pa_dot_pb: f64, p: &T3) -> bool
where
  T1: Vec3,
  T2: Vec3,
  T3: Vec3,
{
  let pa_dot_p = dot_product(pa, p);
  let pb_dot_p = dot_product(pb, p);
  pb_dot_p - pa_dot_pb * pa_dot_p > 0.0 && pa_dot_p - pa_dot_pb * pb_dot_p > 0.0
}

#[allow(clippy::many_single_char_names)]
fn normalized_intersect_point(
  a: &Coo3D,
  b: &Coo3D,
  a_dot_edge_normal: f64,
  b_dot_edge_normal: f64,
) -> UnitVect3 {
  // We note u = pA x pB
  // Intersection vector i defined by
  // lin
  // i = i / ||i||
  let x = b_dot_edge_normal * a.x() - a_dot_edge_normal * b.x();
  let y = b_dot_edge_normal * a.y() - a_dot_edge_normal * b.y();
  let z = b_dot_edge_normal * a.z() - a_dot_edge_normal * b.z();
  let norm = (x * x + y * y + z * z).sqrt();
  // Warning, do not consider the opposite vector!!
  UnitVect3::new_unsafe(x / norm, y / norm, z / norm)
}

#[cfg(test)]
mod tests {
  use super::super::nested::vertices;
  use super::*;

  #[test]
  fn test_vec3() {
    let mut v = Vect3::new(1.0, 2.0, 3.0);
    assert_eq!(
      "x: 1; y: 2; z: 3",
      format!("x: {}; y: {}; z: {}", Vec3::x(&v), Vec3::y(&v), Vec3::z(&v))
    );
    {
      let vref = &v;
      assert_eq!(
        "x: 1; y: 2; z: 3",
        format!("x: {}; y: {}; z: {}", vref.x(), vref.y(), vref.z())
      );
    }
    let vrefmut = &mut v;
    assert_eq!(
      "x: 1; y: 2; z: 3",
      format!("x: {}; y: {}; z: {}", vrefmut.x(), vrefmut.y(), vrefmut.z())
    );
  }

  fn create_polygon_from_lonlat(lonlat: &[(f64, f64)]) -> Polygon {
    Polygon::new(
      lonlat
        .iter()
        .map(|(lon, lat)| LonLat {
          lon: *lon,
          lat: *lat,
        })
        .collect::<Vec<LonLat>>()
        .into_boxed_slice(),
    )
  }

  #[test]
  fn testok_intersect_great_circle_arc_long_edge() {
    // The edge from (60, 60) to (0, -30) is longer than 90 degrees. Its great circle continues
    // beyond (0, -30); crossing it there is not an intersection with the polygon.
    let poly = create_polygon_from_lonlat(&[
      (0.0_f64.to_radians(), -30.0_f64.to_radians()),
      (120.0_f64.to_radians(), -30.0_f64.to_radians()),
      (60.0_f64.to_radians(), 60.0_f64.to_radians()),
    ]);
    // North and east vertices of the depth 5 cell 4110, centred on (358.6, -32.8) deg
    let v = vertices(5, 4110);
    let n = Coo3D::from_sph_coo(v[2].0, v[2].1);
    let e = Coo3D::from_sph_coo(v[1].0, v[1].1);
    assert!(poly.intersect_great_circle_arc(&n, &e).is_none());
    assert!(poly.intersect_great_circle_arc(&e, &n).is_none());
    // A real crossing of the edge from (0, -30) to (120, -30), at lon 60 and
    // lat = atan(tan(-30) / cos(60)), is found in both orders, on the arc
    let a = Coo3D::from_sph_coo(60.0_f64.to_radians(), -20.0_f64.to_radians());
    let b = Coo3D::from_sph_coo(60.0_f64.to_radians(), -70.0_f64.to_radians());
    let expected_lat = ((-30.0_f64).to_radians().tan() / 60.0_f64.to_radians().cos()).atan();
    for (p, q) in [(&a, &b), (&b, &a)] {
      let i = poly.intersect_great_circle_arc(p, q).expect("intersection");
      let i = Coo3D::from_vec3(i.x(), i.y(), i.z());
      assert!(
        (i.lon() - 60.0_f64.to_radians()).abs() < 1e-12,
        "lon {}",
        i.lon().to_degrees()
      );
      assert!(
        (i.lat() - expected_lat).abs() < 1e-12,
        "lat {}",
        i.lat().to_degrees()
      );
    }
  }

  #[test]
  fn testok_intersect_great_circle_arc_edge_longer_than_120() {
    // The edge from (0, 0) to (170, 0) is longer than 120 degrees: points of the rest of the
    // equator, between lon 190 and 340, are closer than 170 degrees to both of its ends.
    let poly = create_polygon_from_lonlat(&[
      (0.0_f64.to_radians(), 0.0_f64.to_radians()),
      (170.0_f64.to_radians(), 0.0_f64.to_radians()),
      (85.0_f64.to_radians(), -30.0_f64.to_radians()),
    ]);
    // This arc crosses the equator near lon 199, outside the polygon
    let a = Coo3D::from_sph_coo(160.0_f64.to_radians(), -80.0_f64.to_radians());
    let b = Coo3D::from_sph_coo(200.0_f64.to_radians(), 10.0_f64.to_radians());
    assert!(poly.intersect_great_circle_arc(&a, &b).is_none());
    assert!(poly.intersect_great_circle_arc(&b, &a).is_none());
    // This one crosses the edge at (100, 0)
    let a = Coo3D::from_sph_coo(100.0_f64.to_radians(), -10.0_f64.to_radians());
    let b = Coo3D::from_sph_coo(100.0_f64.to_radians(), 10.0_f64.to_radians());
    for (p, q) in [(&a, &b), (&b, &a)] {
      let i = poly.intersect_great_circle_arc(p, q).expect("intersection");
      let i = Coo3D::from_vec3(i.x(), i.y(), i.z());
      assert!((i.lon() - 100.0_f64.to_radians()).abs() < 1e-12);
      assert!(i.lat().abs() < 1e-12);
    }
  }

  #[test]
  fn testok_intersect_great_circle_all_edge_longer_than_120() {
    // Same polygon; the meridian great circle at lon 100 / 280 crosses the long edge at
    // (100, 0) only, whatever the orientation of its normal vector
    let poly = create_polygon_from_lonlat(&[
      (0.0_f64.to_radians(), 0.0_f64.to_radians()),
      (170.0_f64.to_radians(), 0.0_f64.to_radians()),
      (85.0_f64.to_radians(), -30.0_f64.to_radians()),
    ]);
    let lon = 100.0_f64.to_radians();
    for sign in [1.0, -1.0] {
      let n = UnitVect3::new_unsafe(-sign * lon.sin(), sign * lon.cos(), 0.0);
      let points = poly.intersect_great_circle_all(&n);
      assert_eq!(points.len(), 2);
      for p in points {
        let p = Coo3D::from_vec3(p.x(), p.y(), p.z());
        assert!(
          (p.lon() - lon).abs() < 1e-12,
          "lon {}",
          p.lon().to_degrees()
        );
      }
    }
  }

  #[test]
  fn testok_is_in_polygon() {
    let v = [(0.0, 0.0), (0.0, 0.5), (0.25, 0.25)];
    let poly = create_polygon_from_lonlat(&v);
    let depth = 3_u8;
    let hash = 305_u64;
    let [(l_south, b_south), (l_east, b_east), (l_north, b_north), (l_west, b_west)] =
      vertices(depth, hash);
    let v = [
      Coo3D::from_sph_coo(l_south, b_south),
      Coo3D::from_sph_coo(l_east, b_east),
      Coo3D::from_sph_coo(l_north, b_north),
      Coo3D::from_sph_coo(l_west, b_west),
    ];
    assert_eq!(poly.contains(&v[0]), false);
    assert_eq!(poly.contains(&v[1]), false);
    assert_eq!(poly.contains(&v[2]), true);
    assert_eq!(poly.contains(&v[3]), true);
  }

  use super::coo3d::{HALF_PI, TWO_PI};
  #[test]
  fn test_intersect_parallel() {
    let v = [(0.1, 0.0), (0.0, 0.5), (0.25, 0.25)];
    let poly = create_polygon_from_lonlat(&v);
    assert_eq!(poly.is_intersecting_parallel(0.12), true);

    let v = [
      (0.0, HALF_PI - 1e-3),
      (TWO_PI / 3.0, HALF_PI - 1e-3),
      (2.0 * TWO_PI / 3.0, HALF_PI - 1e-3),
    ];
    let poly = create_polygon_from_lonlat(&v);
    assert_eq!(poly.is_intersecting_parallel(HALF_PI), false);
  }
}
