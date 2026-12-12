/* (c) 2026 Giorgio Gonnella */

#include "auto-settings-test.h"
#include "auto-settings.h"
#include "reference-decision.h"
#include "test.h"

void auto_settings_test(void) {
  /* the choice of the reference of each segment: segment 4 has three
     references, segment 6 two, segment 1 one; a reference without a
     segment */
  {
    const int segment[] = {4, 4, 4, 6, 6, 1, 0};
    bool allowed[7];
    /* a clear winner in each segment */
    const size_t clear[] = {3, 90, 7, 40, 0, 0, 0};
    test_eq_size(auto_settings_decide_references(segment, NULL, clear,
                                                 7, allowed), 0);
    test_assert(!allowed[0] && allowed[1] && !allowed[2]);
    test_assert(allowed[3] && !allowed[4]);
    test_assert(allowed[5] && allowed[6]);
    /* too few votes in segment 6: it keeps its references */
    const size_t few[] = {3, 90, 7, AUTO_REFERENCE_MIN_VOTES - 1, 0, 0, 0};
    test_eq_size(auto_settings_decide_references(segment, NULL, few, 7,
                                                 allowed),
                 1);
    test_assert(!allowed[0] && allowed[1] && !allowed[2]);
    test_assert(allowed[3] && allowed[4]);
    /* no clear lead in segment 4 (a tie: both are as close, both are
       kept), no vote at all in segment 6 */
    const size_t tie[] = {50, 50, 0, 0, 0, 0, 0};
    test_eq_size(auto_settings_decide_references(segment, NULL, tie, 7,
                                                 allowed),
                 1);
    test_assert(allowed[0] && allowed[1] && !allowed[2]);
    test_assert(allowed[3] && allowed[4]);
    test_assert(!auto_settings_clear_lead(50, 100));
    test_assert(auto_settings_clear_lead(60, 100));
    /* just the share needed; the second reference, with more than
       half the votes of the first, is kept with it */
    const size_t share[] = {60, 40, 0, 30, 14, 0, 0};
    test_eq_size(auto_settings_decide_references(segment, NULL, share,
                                                 7, allowed), 0);
    test_assert(allowed[0] && allowed[1] && !allowed[2]);
    test_assert(allowed[3] && !allowed[4]);
    /* of the two kept in segment 4, the first is the one chosen; none
       is chosen in the segment of one reference */
    bool chosen[7];
    test_eq_size(auto_settings_decide_chosen(segment, NULL, share, 7,
                                             allowed, chosen), 0);
    test_assert(chosen[0] && !chosen[1] && !chosen[2]);
    test_assert(chosen[3] && !chosen[4]);
    test_assert(!chosen[5] && !chosen[6]);
  }
  /* at most AUTO_REFERENCE_MAX_KEPT references are kept in a segment:
     the chosen one and those with most votes; ten references in
     segment 3 */
  {
    const int segment[] = {3, 3, 3, 3, 3, 3, 3, 3, 3, 3};
    bool allowed[10], chosen[10];
    /* close contenders in all but one: nine are close, six are kept (the
       chosen, the second, and the first of the equal ones) */
    const size_t close[] = {100, 60, 55, 55, 55, 55, 55, 55, 55, 10};
    test_eq_size(auto_settings_decide_chosen(segment, NULL, close, 10,
                                             allowed, chosen), 0);
    for (size_t i = 0; i < 10; i++)
      test_assert(allowed[i] == (i < AUTO_REFERENCE_MAX_KEPT));
    test_assert(chosen[0]);
    /* too few votes for a choice: no reference can be left out, the
       references with votes may all be of another subtype */
    const size_t few[] = {5, 4, 3, 2, 1, 1, 1, 1, 0, 0};
    test_eq_size(auto_settings_decide_references(segment, NULL, few, 10,
                                                 allowed), 1);
    for (size_t i = 0; i < 10; i++)
      test_assert(allowed[i]);
  }
  /* a segment with too few votes follows the subtype of the clear
     segments: of the ten references of that subtype in segment 3, six are
     kept; segment 1 is clear with a reference of the subtype */
  {
    const int segment[] = {1, 1, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3};
    const int subtype[] = {0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1};
    const size_t votes[] = {90, 0, 5, 4, 3, 2, 1, 1, 1, 0, 0, 0};
    bool allowed[12];
    test_eq_size(auto_settings_decide_references(segment, subtype, votes,
                                                 12, allowed), 0);
    for (size_t i = 2; i < 12; i++)
      test_assert(allowed[i] == (i < 2 + AUTO_REFERENCE_MAX_KEPT));
  }
  /* a sample of which few probes are located by their k-mers is mostly
     not influenza: its read ends are located by their k-mers only; not
     one with too few probes tried */
  {
    test_assert(auto_settings_kmers_only(16000, 147));
    test_assert(auto_settings_kmers_only(16000, 1636));
    test_assert(!auto_settings_kmers_only(16000, 7082));
    test_assert(!auto_settings_kmers_only(16000, 16000));
    test_assert(!auto_settings_kmers_only(AUTO_REFERENCE_MIN_PROBES - 1, 0));
    test_assert(auto_settings_kmers_only(AUTO_REFERENCE_MIN_PROBES, 199));
    test_assert(!auto_settings_kmers_only(AUTO_REFERENCE_MIN_PROBES, 200));
  }
  /* the votes of the references of a subtype are counted together:
     segment 4 has four references of the subtype 0 and one of the
     subtype 1, which leads among the references but not among the
     subtypes */
  {
    const int segment[] = {4, 4, 4, 4, 4};
    const int subtype[] = {0, 0, 0, 0, 1};
    const size_t votes[] = {95, 61, 15, 7, 153};
    bool allowed[5];
    test_eq_size(auto_settings_decide_references(segment, subtype, votes,
                                                 5, allowed), 0);
    /* the subtype 0 has 178 votes of the 331 of the segment: it is
       clear, and its reference with most votes is chosen, with the one
       of the subtype with more than half its votes */
    test_assert(allowed[0] && allowed[1] && !allowed[2] && !allowed[3]);
    test_assert(!allowed[4]);
    /* with the votes of the subtype 1 above the share, it is chosen */
    const size_t other[] = {30, 20, 10, 5, 200};
    test_eq_size(auto_settings_decide_references(segment, subtype, other,
                                                 5, allowed), 0);
    test_assert(!allowed[0] && allowed[4]);
    /* no subtype above the share: the reference with most votes */
    const size_t split[] = {60, 40, 0, 0, 110};
    test_eq_size(auto_settings_decide_references(segment, subtype, split,
                                                 5, allowed), 0);
    test_assert(!allowed[0] && allowed[4]);
  }
  /* the references as close as the chosen one are kept with it: in the
     HA (segment 4) those of its subtype, in the other segments (7)
     those of any subtype */
  {
    const int segment[] = {4, 4, 4, 4, 7, 7, 7, 7};
    const int subtype[] = {0, 0, 0, 1, 0, 0, 1, 2};
    const size_t votes[] = {100, 60, 40, 90, 100, 30, 60, 50};
    bool allowed[8];
    test_eq_size(auto_settings_decide_references(segment, subtype, votes,
                                                 8, allowed), 0);
    test_assert(allowed[0] && allowed[1] && !allowed[2] && !allowed[3]);
    test_assert(allowed[4] && !allowed[5] && allowed[6] && allowed[7]);
    test_assert(auto_settings_close(50, 100));
    test_assert(!auto_settings_close(49, 100));
  }
  /* outside the HA and the NA the votes are not counted by subtype: a
     subtype with many references, each a little farther from the reads,
     does not win over one closer reference of another subtype */
  {
    const int segment[] = {7, 7, 7, 7, 7};
    const int subtype[] = {0, 0, 0, 0, 1};
    const size_t votes[] = {30, 30, 25, 25, 80};
    bool allowed[5];
    test_eq_size(auto_settings_decide_references(segment, subtype, votes,
                                                 5, allowed), 0);
    test_assert(!allowed[0] && !allowed[1] && !allowed[2] && !allowed[3]);
    test_assert(allowed[4]);
  }
  /* a segment with too few votes which follows the common subtype keeps
     all the references of that subtype: segment 4 (HA) is clear for
     subtype 1, segment 7 has two references of it */
  {
    const int segment[] = {4, 4, 7, 7, 7, 7};
    const int subtype[] = {0, 1, 0, 1, 1, 2};
    const size_t votes[] = {0, 90, 1, 2, 0, 0};
    bool allowed[6];
    test_eq_size(auto_settings_decide_references(segment, subtype, votes,
                                                 6, allowed), 0);
    test_assert(!allowed[0] && allowed[1]);
    test_assert(!allowed[2] && allowed[3] && allowed[4] && !allowed[5]);
  }
  /* segments without a clear choice follow the clear ones: three
     subtypes (0, 1, 2) with a reference each in the segments 4, 6, 7
     and 8 */
  {
    const int segment[] = {4, 4, 4, 6, 6, 6, 7, 7, 7, 8, 8, 8};
    const int subtype[] = {0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2};
    bool allowed[12];
    /* segments 4 and 6 are clear for subtype 1; segment 7 has too few
       votes; in segment 8 subtype 2 leads, subtype 1 is close */
    const size_t follow[] = {5, 90, 5, 0, 40, 2, 3, 0, 1, 0, 40, 50};
    test_eq(auto_settings_common_subtype(segment, subtype, follow, 12), 1,
            int, "%d");
    test_eq_size(auto_settings_decide_references(segment, subtype, follow,
                                                 12, allowed), 0);
    test_assert(!allowed[0] && allowed[1] && !allowed[2]);
    test_assert(!allowed[3] && allowed[4] && !allowed[5]);
    test_assert(!allowed[6] && allowed[7] && !allowed[8]);
    /* (in segment 8 the leader is as close as the reference of the
       common subtype: it is kept with it) */
    test_assert(!allowed[9] && allowed[10] && allowed[11]);
    /* in segment 8 the reference of the common subtype is not close:
       the one with most votes is chosen */
    const size_t far[] = {5, 90, 5, 0, 40, 2, 3, 0, 1, 0, 24, 50};
    test_eq_size(auto_settings_decide_references(segment, subtype, far, 12,
                                                 allowed), 0);
    test_assert(!allowed[9] && !allowed[10] && allowed[11]);
    /* the clear segments disagree: the subtype of most of them, then
       the one with most votes */
    const size_t most[] = {90, 5, 5, 0, 40, 2, 0, 30, 0, 0, 0, 0};
    test_eq(auto_settings_common_subtype(segment, subtype, most, 12), 1,
            int, "%d");
    const size_t votes_tie[] = {90, 5, 5, 0, 40, 2, 0, 0, 0, 0, 0, 0};
    test_eq(auto_settings_common_subtype(segment, subtype, votes_tie, 12),
            0, int, "%d");
    /* no clear segment: as without subtypes */
    const size_t none[] = {50, 50, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0};
    test_eq(auto_settings_common_subtype(segment, subtype, none, 12), -1,
            int, "%d");
    test_eq_size(auto_settings_decide_references(segment, subtype, none, 12,
                                                 allowed), 3);
    test_assert(allowed[0] && !allowed[1] && !allowed[2]);
    test_assert(allowed[3] && allowed[4] && allowed[5]);
    /* the HA and the NA never follow: with the other segments clear
       for subtype 1 and too few votes of their own, they keep all their
       references */
    const int with_internal[] = {4, 4, 4, 6, 6, 6, 7, 7, 7, 8, 8, 8};
    const size_t own[] = {1, 0, 4, 0, 0, 0, 3, 90, 1, 0, 40, 2};
    test_eq(auto_settings_common_subtype(with_internal, subtype, own, 12),
            1, int, "%d");
    test_eq_size(auto_settings_decide_references(with_internal, subtype,
                                                 own, 12, allowed), 2);
    test_assert(allowed[0] && allowed[1] && allowed[2]);
    test_assert(allowed[3] && allowed[4] && allowed[5]);
    test_assert(!allowed[6] && allowed[7] && !allowed[8]);
    /* ... and with votes but no clear lead, they take their leader, not
       the close reference of the common subtype */
    const size_t lead[] = {0, 40, 50, 0, 0, 0, 3, 90, 1, 0, 40, 2};
    auto_settings_decide_references(with_internal, subtype, lead, 12,
                                    allowed);
    test_assert(!allowed[0] && !allowed[1] && allowed[2]);
    /* references without a subtype do not follow */
    const int unknown[] = {0, 1, 2, 0, 1, 2, -1, -1, -1, 0, 1, 2};
    test_eq_size(auto_settings_decide_references(segment, unknown, follow,
                                                 12, allowed), 1);
    test_assert(allowed[6] && allowed[7] && allowed[8]);
  }
  test_eq(auto_settings_max_errors(0.01), AUTO_MAX_ERRORS_LOW, double,
          "%g");
  test_eq(auto_settings_max_errors(AUTO_MAX_ERRORS_HIGH_RATE),
          AUTO_MAX_ERRORS_HIGH, double, "%g");
  test_eq(auto_settings_max_errors(0.1), AUTO_MAX_ERRORS_HIGH, double,
          "%g");
  /* -e auto: measured on Nanopore reads, not on Illumina reads */
  {
    options_t opts = {.max_errors = OPTIONS_MAX_ERRORS_AUTO};
    auto_settings_t autos;
    auto_settings_init(&autos, &opts);
    test_assert(autos.max_errors.automatic && auto_settings_pending(&autos));
    auto_settings_free(&autos);
    opts.illumina = true;
    auto_settings_init(&autos, &opts);
    test_assert(!autos.max_errors.automatic &&
                !auto_settings_pending(&autos));
    test_eq(autos.max_errors.value, AUTO_MAX_ERRORS_ILLUMINA, double, "%g");
    auto_settings_free(&autos);
    opts.max_errors = 0.1;
    auto_settings_init(&autos, &opts);
    test_eq(autos.max_errors.value, 0.1, double, "%g");
    auto_settings_free(&autos);
  }
}
