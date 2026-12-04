/*
 * This file is part of Betaflight.
 *
 * Betaflight is free software. You can redistribute this software
 * and/or modify this software under the terms of the GNU General
 * Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later
 * version.
 *
 * Betaflight is distributed in the hope that they will be
 * useful, but WITHOUT ANY WARRANTY; without even the implied
 * warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public
 * License along with this software.
 *
 * If not, see <http://www.gnu.org/licenses/>.
 */

#pragma once

// DWT cycle profile of the on-board position EKF (-DUSE_POS_EKF_PROF only): where a posEkfTask call spends its cycles.
// Slots are inclusive wall time (interrupts that preempt the task are in it); the sub-stage slots (BUILDH .. FIXQ) count
// every call, inside an item or not, and so overlap with the item slots. CLI: ekfprof, ekfprof reset.

#ifdef USE_POS_EKF_PROF

#include <stdbool.h>
#include <stdint.h>

#include "platform.h"

#include "drivers/system.h"
#include "flight/pos_ekf_core.h"

#define POS_EKF_PROF_MHZ        170u

enum {
    POS_EKF_PROF_TASK,
    POS_EKF_PROF_LINK_PRE,
    POS_EKF_PROF_PRED,
    POS_EKF_PROF_ITEM0,                                             // + POS_EKF_ITEM_*
    POS_EKF_PROF_BUILDH = POS_EKF_PROF_ITEM0 + POS_EKF_ITEM_N,      // buildHpos, buildHyaw
    POS_EKF_PROF_PHT,
    POS_EKF_PROF_FUSE,                                              // scalarFuseH, fuse2 (the pHt of a fix is its own slot)
    POS_EKF_PROF_HISTCORR,
    POS_EKF_PROF_COVCLAMP,
    POS_EKF_PROF_CAP,                                               // capLocate, capPos, capPsi
    POS_EKF_PROF_FIXQ,                                              // posEkfFixMask (posEkfFix) queueing
    POS_EKF_PROF_PFLUSH_EXT,                                        // pFlush outside the item loop
    POS_EKF_PROF_LINK_POST,
    POS_EKF_PROF_N,
    POS_EKF_PROF_NONE = 0xFF
};

typedef struct {
    uint32_t n, min, max;
    uint64_t sum;
} posEkfProfSlot_t;

#define POS_EKF_PROF_HIST_N     8
extern posEkfProfSlot_t posEkfProf[POS_EKF_PROF_N];
extern uint32_t posEkfProfHist[POS_EKF_PROF_HIST_N];                // TASK: <20, 20-30, 30-40, 40-50, 50-75, 75-100, 100-150, >=150 us
extern uint16_t posEkfProfWorstItems;                               // the worst TASK call: e->lastItems, e->lastCost
extern uint32_t posEkfProfWorstCost;
extern uint32_t posEkfProfCuts, posEkfProfStale;                    // the EKF's deadlineCuts and staleFixes counters (since boot)
extern uint32_t posEkfProfT0;                                       // cycle counter at the start of the task / after posEkfPredict
extern bool posEkfProfInItem;                                       // inside the item loop
void posEkfProfReset(void);
const char *posEkfProfName(int slot);

static inline void posEkfProfAdd(unsigned slot, uint32_t cycles)
{
    if (slot >= POS_EKF_PROF_N) {
        return;
    }
    posEkfProfSlot_t *s = &posEkfProf[slot];
    if (!s->n || cycles < s->min) {
        s->min = cycles;
    }
    if (cycles > s->max) {
        s->max = cycles;
    }
    s->n++;
    s->sum += cycles;
}

typedef struct {
    uint32_t t0;
    unsigned slot;
} posEkfProfScope_t;

static inline void posEkfProfScopeEnd(posEkfProfScope_t *s)
{
    posEkfProfAdd(s->slot, getCycleCounter() - s->t0);
}

// times the rest of the enclosing block, early returns included
#define POS_EKF_PROF_SCOPE(slot_) \
    posEkfProfScope_t profScope_ __attribute__((cleanup(posEkfProfScopeEnd), unused)) = { getCycleCounter(), (slot_) }

#else

#define POS_EKF_PROF_SCOPE(slot_) ((void)0)

#endif
