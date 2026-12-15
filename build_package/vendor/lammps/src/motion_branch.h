// GPL-2.0-or-later. Fixed-plane transport, using the two kicks of velocity Verlet.
#ifndef AEOLIAN_MOTION_BRANCH_H
#define AEOLIAN_MOTION_BRANCH_H
#include <array>

namespace AeolianBranch {
enum Column {P_START, P_END, J_DRAG, J_CONTACT, P_IN, P_OUT, STAY, ENTER, LEAVE,
             N_IN, N_OUT, TAKEOFFS, LANDINGS, MICRO, N, MASS, Q, UP, DOWN,
             LOW, MID, HIGH, INJECTED_TYPE, STATES, ORIGINS=STATES+6, SUPPORTED=ORIGINS+5, INDIRECT, MIXED, SIZE};
using Window = std::array<double,SIZE>;
constexpr const char *header =
  "P_start,P_end,J_drag,J_contact,P_in,P_out,delta_stay,delta_enter,delta_leave,"
  "n_in,n_out,n_takeoffs,n_landings,n_micro,N_layer,M_layer,Q_layer,Q_up,Q_down_or_level,"
  "Q_height_0_2mm,Q_height_2_12mm,Q_height_ge12mm,Q_type3,"
  "Q_rest,Q_creep,Q_short_flight,Q_saltation,Q_unknown_air,Q_bed_activity,"
  "Q_origin_unknown,Q_origin_splash_candidate,Q_origin_rebound,Q_origin_aerodynamic_candidate,Q_origin_injected,Q_supported";

inline void budget(Window &a, bool before, bool after, double old_p, double half_p,
                   double new_p, double old_drag, double drag, double old_contact,
                   double contact, double half_dt, bool first, bool last) {
  if (before) {
    if (first) a[P_START] += old_p;
    a[J_DRAG] += half_dt * old_drag;
    a[J_CONTACT] += half_dt * old_contact;
  }
  if (after) {
    if (last) a[P_END] += new_p;
    a[J_DRAG] += half_dt * drag;
    a[J_CONTACT] += half_dt * contact;
  }
  if (before && after) a[STAY] += new_p-old_p;
  if (!before && after) { a[P_IN] += half_p; a[ENTER] += new_p; ++a[N_IN]; }
  if (before && !after) { a[P_OUT] += half_p; a[LEAVE] -= old_p; ++a[N_OUT]; }
}
}
#endif
