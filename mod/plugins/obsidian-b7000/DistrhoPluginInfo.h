#ifndef DISTRHO_PLUGIN_INFO_H_INCLUDED
#define DISTRHO_PLUGIN_INFO_H_INCLUDED

#define DISTRHO_PLUGIN_BRAND       "Leigh Pierce"
#define DISTRHO_PLUGIN_NAME        "Obsidian B7000"
#define DISTRHO_PLUGIN_URI         "urn:mod-cookbook:obsidian-b7000"

#define DISTRHO_PLUGIN_HAS_UI       0
#define DISTRHO_PLUGIN_IS_RT_SAFE   1
#define DISTRHO_PLUGIN_NUM_INPUTS   1
#define DISTRHO_PLUGIN_NUM_OUTPUTS  1
#define DISTRHO_PLUGIN_WANT_STATE   1

// Control ports, in TTL order. The bypass port is always last.
enum Parameters {
    kMaster = 0,
    kBlend,
    kLevel,
    kDrive,
    kBass,
    kLoMids,
    kHiMids,
    kTreble,
    kAttack,
    kGrunt,
    kLoMidFreq,
    kHiMidFreq,
    kDistortion,
    kInput,
    kOutput,
    kOversampling,
    kCab,
    kBypass,
    kParameterCount
};

enum States {
    kStateCabFile = 0,
    kStateCount
};

#endif
