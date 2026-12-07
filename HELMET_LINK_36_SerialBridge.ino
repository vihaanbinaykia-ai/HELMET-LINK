/*
  HELMET_LINK_36_SerialBridge -- acquisition and DSP on the ESP32-S3;
  the browser dashboard runs on a companion laptop or phone browser.
  =======================================================================
  Seeed XIAO ESP32-S3 : dual-core Xtensa LX7, single-precision FPU,
  512 KB SRAM, 8 MB PSRAM. All three matter here and all three are used.

  CORE SPLIT
    Core 1   capture + FFT + metrics. Pinned, high priority. Paced by a
             hardware timer, so between samples the core is genuinely idle
             instead of spinning -- see captureTask.
    Core 0   USB serial protocol. It serves dashboard requests without
             competing with timing-critical acquisition.

  DATA PATH
    sensors -> ring buffer (SRAM) -> trigger -> 2000-sample window
            -> Welch / coherence / H(f) on core 1 -> event + spectra in PSRAM
            -> JSON + CSV over USB serial -> laptop-hosted dashboard

  WHAT CHANGED FROM IRIS_20/21
    1. FREE RUNNING. No ARM button. The board listens continuously and
       captures whatever arrives. RUN/PAUSE exists only for handling the
       helmet without filling PSRAM with noise.
    2. RETENTION. Valid captures and rejected ones live in separate rings,
       so a run of clipped strikes can never evict good data.
    3. SPECTRA ARE KEPT. Pxx, Pyy and coherence are stored per event and
       served, so H(f) can be looked at instead of taken on faith.
    4. RINGDOWN IS VISIBLE. The overview plot decimated 2000 points to 400,
       which turned a 4 ms ringdown into three pixels. There is now a
       full-rate zoom on the signed dominant axis.
    5. OUTER SENSOR IS AUTO-DETECTED. Swap the ADXL375 for the second
       KX134 and reflash; nothing to edit. One line overrides it.
    6. BASELINE IS A DISTRIBUTION. Mean and SD over N captures, held in
       NVS across reboots, and the liner verdict is a z-score.
    7. MOUNT-RESONANCE DIAGNOSTIC. See MOUNT DIAGNOSTIC below.

  IRIS competition posture:
    Show this as a helmet-liner transfer instrument, not a concussion detector.
    A concussion-scale number is only a literature reference beside the data.
    It is not computed as a risk score and is withheld on clipped/incoherent
    captures.

  HELMET-LINK measures a HELMET property. It is not a head-kinematics or concussion
  instrument and nothing in this file may be made to imply that it is.

  HELMET-LINK project - Vihaan Binaykia
*/

#include <SPI.h>
#include <Preferences.h>
#include <SparkFun_KX13X.h>
// LSM6DSV16X is a shell-mounted, supplementary 6-axis IMU. It provides an
// approximate shell-rotation record and a cross-check accelerometer trace;
// it is deliberately not part of the shell-to-liner H(f) calculation.
#define HELMET_USE_LSM6DSV16X 1

#include "iris_dsp.h"

// ============================ CONFIG ============================
// ---- OUTER SENSOR: the one line. AUTO probes the chip and picks. ----
#define SENSOR_AUTO   0
#define SENSOR_ADXL   1
#define SENSOR_KX     2
#define OUTER_SENSOR  SENSOR_AUTO      // <<<< AUTO / SENSOR_ADXL / SENSOR_KX

#define PIN_SCK 7
#define PIN_MISO 8
#define PIN_MOSI 9
#define CS_OUT   1              // D0 : outer  (ADXL375 or KX134)
#define CS_IN    2              // D1 : inner  (KX134, always)
#define CS_LSM   4              // D3 : LSM6DSV16X, SPI mode 3

// ---- POWER ----
// The battery rocker is the only power control: battery -> rocker -> XIAO
// BAT. Firmware starts immediately after the rocker is switched on.

// Gyro is sampled slower than the accelerometers because shell rotation is
// lower-bandwidth and the capture loop must stay cool.
#define GYRO_POLL_DIV      8        // poll every 8 accel samples, about 400 Hz
#define GYRO_FULL_SCALE_DPS 4000.0f  // LSM6DSV16X CTRL6 = +-4000 dps
#define GYRO_CLIP_DPS       3900.0f // conservative per-axis rail warning

// ---- AXIS CONVENTION, as physically mounted on this helmet ----
// Measured and fixed by Vihaan, 2026-09. Every axis number in the dashboard
// and the CSV is in this frame. Written down here because a sign convention
// that lives only in somebody's memory is a convention that will be wrong in
// six months, and impact localisation later depends on it entirely.
//        -X  front        +X  back
//        -Y  left         +Y  right
//        +Z  outward (out of the shell)   -Z  inward (toward the head)
// So a crown/normal hit is identified mostly by Z dominance. The sign of
// the pulse depends on shell rebound and sensor mounting, so localisation
// uses X/Y sign for side and Z dominance for normal-vs-oblique character.
#define AXIS_NOTE "x: -front/+back   y: -left/+right   z: +out/-in"

#define N_TOTAL     2000        // 624 ms at 3205 Hz
#define N_PRE        400        // samples kept from before the trigger
#define SAMPLE_US    312        // 3205 Hz -- matches the sensors' 3200 Hz ODR
#define ZOOM_PRE      64        // samples before trigger in the browser zoom
#define ZOOM_N       512        // full-rate signed samples exported for the zoom
#define HIT_FIRST_RESPONSE_FRACTION 0.25f
#define HIT_TANGENTIAL_MIN          0.35f

// Storage is split so a bad run cannot destroy a good one. Twenty clipped
// strikes in a row used to push every valid capture out of the ring.
#define KEEP_N        18        // slots reserved for VALID captures
#define REJECT_N       6        // slots for rejected ones, kept for diagnosis
#define MAX_EVENTS   (KEEP_N+REJECT_N)

// After a capture the pre-trigger window is full of the previous event's
// ringdown, so a re-trigger would record an echo and call it an impact.
// Two independent guards: wall-clock, and a full N_PRE of fresh samples.
#define REFRACTORY_MS  400

// *** MEASURED, not nominal. ***
// This ADXL375 was checked against gravity per axis with no curve fitting:
// face down, average 3000 samples, invert, average again, difference = 2 g.
//        X 28.48   Y 28.47   Z 27.92 counts/g     spread 2.0%
// -> 35.3 mg/LSB, NOT the datasheet's 44/49/54. The part is 20% below the
// datasheet MINIMUM but internally consistent to 2%, so it is usable with
// the right constant. Using 49 made every reading 39% too high.
// Re-run IRIS_14_ScaleCheck if the sensor is ever replaced.
#define ADXL_G_PER_LSB 0.0353f
#define CLIP_ADXL    140.0f     // full scale = 4096*0.0353 = +-145 g
#define CLIP_KX       62.0f     // KX134 at GSEL=64g rails at 64.00 g

// ---- THE USABLE STRIKE-ENERGY WINDOW ----
// Measured on this rig over 10 un-clipped captures: the inner/outer peak
// ratio FALLS as the strike gets harder --  2.1x at 8 g, 1.5x at 28 g,
// 0.76x at 50 g, ~0.44x at 150 g. Log-log fit  ratio = 6.0 * outer^-0.44
// (r^2 = 0.45, n = 10, p ~ 0.03 -- real but not yet firmly established).
//
// That is EPS behaving like EPS: nearly linear-elastic at small strain, then
// yielding into its crush plateau, which is the whole point of the material.
// The consequence for us is severe though: H is a function of how hard you
// hit, so a baseline is only meaningful against strikes of the SAME energy.
//
// Upper bound: the fit predicts the inner passes 85% of its 64 g rail at
// about outer 50 g, so stay under 40 g to keep headroom.
// Lower bound: below ~15 g the high band stops being coherent (one capture
// at 7.6 g returned 4% coherence in 800-1500 Hz -- nothing to measure).
#define STRIKE_LO   15.0f       // g on the OUTER channel
#define STRIKE_HI   40.0f

float trigThreshold = 8.0f;     // g, on the INNER (quiet) channel
bool  trigOnInner   = true;

// ---- BASELINE: a distribution, not a number. ----
// A single "good" H and a 1.15x threshold was an arbitrary line. Liner
// batches, strike energy and mounting all move H, so the question is not
// "is H bigger" but "is H bigger THAN THIS HELMET'S OWN SCATTER". Mean and
// SD over N good-liner captures turn the verdict into a z-score, which is a
// statement that can be defended. Held in NVS so a power cycle does not
// erase the only reference the device has.
#define SEEDED_BASE_H   2.1027f
#define SEEDED_BASE_SD  0.6641f
#define SEEDED_BASE_N   15
// Seeded from 2026-09-07 screw-mounted ADXL375 captures:
// events 5,6,10,16,18,23,29,30,32,33,35,36,37,41,43.
// Replace this on-device after a cleaner controlled baseline run.
float baseH = SEEDED_BASE_H, baseSD = SEEDED_BASE_SD; int baseN = SEEDED_BASE_N;
Preferences prefs;

// ============================ SENSORS ============================
SPISettings SET_ADXL(5000000, MSBFIRST, SPI_MODE3);
SPISettings SET_KX  (4000000, MSBFIRST, SPI_MODE3);
SPISettings SET_LSM (4000000, MSBFIRST, SPI_MODE3);
SparkFun_KX134_SPI kxIn, kxOut;
outputData kxData;
bool  okOut=false, okIn=false;
bool  outerIsKX=false;          // decided at boot, see probeOuter()
float railOut=CLIP_ADXL;        // follows outerIsKX
const float railIn = CLIP_KX;   // inner is always a KX134

bool gyroReady=false;
float gyroLatest[3]={0,0,0};    // deg/s, LSM6DSV16X shell gyro
float imuAccelLatest[3]={0,0,0}; // g, supplementary LSM shell acceleration

// calibration -- offsets measured at runtime, gains from iris_calibrate.py.
// Left at 1.0 until a fit actually PASSES; a rejected fit's numbers are
// noise, and baking those in is worse than no calibration at all.
float offOut[3]={0,0,0}, offIn[3]={0,0,0};
float gainOut[3]={1,1,1}, gainIn[3]={1,1,1};

static inline void adxlRaw(int16_t *v){
  uint8_t b[6];
  SPI.beginTransaction(SET_ADXL); digitalWrite(CS_OUT,LOW);
  SPI.transfer(0x32|0x80|0x40);
  for(int i=0;i<6;i++) b[i]=SPI.transfer(0);
  digitalWrite(CS_OUT,HIGH); SPI.endTransaction();
  v[0]=(int16_t)((b[1]<<8)|b[0]); v[1]=(int16_t)((b[3]<<8)|b[2]);
  v[2]=(int16_t)((b[5]<<8)|b[4]);
}
static inline void adxlWr(uint8_t r,uint8_t v){
  SPI.beginTransaction(SET_ADXL); digitalWrite(CS_OUT,LOW);
  SPI.transfer(r&0x7F); SPI.transfer(v);
  digitalWrite(CS_OUT,HIGH); SPI.endTransaction(); delay(5);
}
static inline uint8_t adxlRd(uint8_t r){
  SPI.beginTransaction(SET_ADXL); digitalWrite(CS_OUT,LOW);
  SPI.transfer(r|0x80); uint8_t v=SPI.transfer(0);
  digitalWrite(CS_OUT,HIGH); SPI.endTransaction(); return v;
}
static inline uint8_t lsmRd(uint8_t r){
  SPI.beginTransaction(SET_LSM); digitalWrite(CS_LSM,LOW);
  SPI.transfer(r|0x80); uint8_t v=SPI.transfer(0);
  digitalWrite(CS_LSM,HIGH); SPI.endTransaction(); return v;
}
static inline void lsmWr(uint8_t r,uint8_t v){
  SPI.beginTransaction(SET_LSM); digitalWrite(CS_LSM,LOW);
  SPI.transfer(r&0x7F); SPI.transfer(v);
  digitalWrite(CS_LSM,HIGH); SPI.endTransaction(); delayMicroseconds(50);
}
static inline bool readLsmImu(float *dps, float *accel){
#if HELMET_USE_LSM6DSV16X
  if(!gyroReady) return false;
  uint8_t b[12];
  SPI.beginTransaction(SET_LSM); digitalWrite(CS_LSM,LOW);
  SPI.transfer(0x22|0x80);              // OUTX_L_G through OUTZ_H_A
  for(int i=0;i<12;i++) b[i]=SPI.transfer(0);
  digitalWrite(CS_LSM,HIGH); SPI.endTransaction();
  int16_t gx=(int16_t)((b[1]<<8)|b[0]), gy=(int16_t)((b[3]<<8)|b[2]);
  int16_t gz=(int16_t)((b[5]<<8)|b[4]), ax=(int16_t)((b[7]<<8)|b[6]);
  int16_t ay=(int16_t)((b[9]<<8)|b[8]), az=(int16_t)((b[11]<<8)|b[10]);
  dps[0]=gx*(GYRO_FULL_SCALE_DPS/32768.0f);
  dps[1]=gy*(GYRO_FULL_SCALE_DPS/32768.0f);
  dps[2]=gz*(GYRO_FULL_SCALE_DPS/32768.0f);
  accel[0]=ax*(16.0f/32768.0f); accel[1]=ay*(16.0f/32768.0f);
  accel[2]=az*(16.0f/32768.0f);          // CTRL8 = +-16 g
  return true;
#else
  dps[0]=dps[1]=dps[2]=accel[0]=accel[1]=accel[2]=0; return false;
#endif
}

// One abstraction, so the ADXL<->KX swap touches nothing downstream.
// This is a runtime branch, not a #if: the board decides at boot. One
// predictable branch per sample against ~50 us of SPI is not measurable,
// and it means the second KX134 can be fitted without editing anything.
static inline bool readOuter(float *g){
  if(outerIsKX){
    outputData d;
    if(!kxOut.getAccelData(&d)) return false;
    float r[3]={d.xData,d.yData,d.zData};
    for(int i=0;i<3;i++) g[i]=(r[i]-offOut[i])*gainOut[i];
    return true;
  }
  int16_t r[3]; adxlRaw(r);
  for(int i=0;i<3;i++) g[i]=(r[i]*ADXL_G_PER_LSB-offOut[i])*gainOut[i];
  return true;
}
static inline bool readInner(float *g){
  if(!kxIn.getAccelData(&kxData)) return false;
  float r[3]={kxData.xData,kxData.yData,kxData.zData};
  for(int i=0;i<3;i++) g[i]=(r[i]-offIn[i])*gainIn[i];
  return true;
}
static inline float mag3(const float *v){
  return sqrtf(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
}
static inline float clamp01(float v){
  return v<0 ? 0 : (v>1 ? 1 : v);
}

static void configKX(SparkFun_KX134_SPI &k){
  k.softwareReset(); delay(50);
  k.enableAccel(false);
  k.setRange(SFE_KX134_RANGE64G);   // 64 g is this part's ceiling, full stop
  k.writeRegisterByte(0x21,0x4C);   // ODCNTL: 3200 Hz, lpro=1 -> BW 1600 Hz
  k.enableDataEngine();
  k.enableAccel(true);
  delay(100);                       // datasheet: PC1 -> valid output
}

static void configImu(){
#if HELMET_USE_LSM6DSV16X
  uint8_t who = lsmRd(0x0F);
  if(who==0x70){
    lsmWr(0x12,0x01); delay(20);       // CTRL3: software reset
    lsmWr(0x12,0x44);                  // BDU + IF_INC: stable burst reads
    lsmWr(0x17,0x03);                  // CTRL8: accelerometer +-16 g
    lsmWr(0x15,0x0C);                  // CTRL6: gyro +-4000 dps
    lsmWr(0x10,0x08);                  // CTRL1: accelerometer 480 Hz
    lsmWr(0x11,0x08);                  // CTRL2: gyro 480 Hz
    gyroReady=true;
    Serial.printf("  LSM6DSV16X ready  WHO_AM_I 0x%02X  gyro +-4000 dps, accel +-16 g\n", who);
  } else {
    gyroReady=false;
    Serial.printf("  LSM6DSV16X NOT FOUND  WHO_AM_I 0x%02X -- transfer measurement remains available\n", who);
  }
#else
  gyroReady=false;
  Serial.println(F("  LSM6DSV16X disabled at compile time"));
#endif
}

static inline void pollImu(){
  float g[3], a[3];
  if(readLsmImu(g,a)) for(int i=0;i<3;i++){
    gyroLatest[i]=g[i]; imuAccelLatest[i]=a[i];
  }
}

// Probe the outer socket. The KX134 answers 0x46 at WHO_AM_I (0x13); the
// ADXL375 answers 0xE5 at DEVID (0x00). Both are read over the same SPI
// mode 3, so one probe order works for either part.
//
// The KX is tried FIRST and on its own transaction, because an Adafruit-
// style ADXL init on a shared bus was already proven in this project to
// leave the KX unresponsive. Ask the fragile part before touching anything.
static void probeOuter(){
#if OUTER_SENSOR == SENSOR_ADXL
  outerIsKX=false;
#elif OUTER_SENSOR == SENSOR_KX
  outerIsKX=true;
#else
  outerIsKX = kxOut.begin(SPI,SET_KX,CS_OUT);
  if(!outerIsKX) Serial.println(F("  outer: no KX134 answered, trying ADXL375"));
#endif
  if(outerIsKX){
    if(OUTER_SENSOR!=SENSOR_AUTO) okOut = kxOut.begin(SPI,SET_KX,CS_OUT);
    else                          okOut = true;
    if(okOut) configKX(kxOut);
    railOut = CLIP_KX;
    Serial.printf("  outer KX134   %s   rail +-%.0f g\n", okOut?"ready":"NOT FOUND", railOut);
  } else {
    okOut = (adxlRd(0x00)==0xE5);
    if(okOut){ adxlWr(0x31,0x0B); adxlWr(0x2C,0x0F); adxlWr(0x2D,0x08); }
    railOut = CLIP_ADXL;
    Serial.printf("  outer ADXL375 %s   rail +-%.0f g\n", okOut?"ready":"NOT FOUND", railOut);
  }
}

// ==================== EVENT STORE (PSRAM) ====================
// *** WHY THE AXES ARE KEPT, NOT JUST |a| ***
// |a| = sqrt(x^2+y^2+z^2) RECTIFIES the waveform: negative half-cycles fold
// up, doubling frequencies and creating harmonics that were never in the
// signal. Those land inside 200-600 Hz and bias H(f) TOWARD 1 -- they make
// the liner look WORSE at isolating than it is. Measured on synthetic data
// with a known answer:
//        true |H| 0.383  ->  from |a|            0.605
//                        ->  from a signed axis  0.212
// So: magnitude for peak g and severity, SIGNED single axis for every
// spectrum. Both are stored.
//
// The SPECTRA are stored too, which IRIS_20 did not do. H(f) was being
// reduced to one number and the evidence discarded, which meant a strange
// |H| could not be looked into after the fact. 3 KB per event buys that back.
struct Event {
  uint32_t id, epoch_ms;
  Metrics  m;
  float   *aOut;      // 3*N_TOTAL, PSRAM : x,y,z interleaved, signed
  float   *aIn;
  float   *gyro;      // 3*N_TOTAL, deg/s, LSM shell gyro
  float   *imuAccel;  // 3*N_TOTAL, g, LSM shell acceleration (supplementary)
  uint32_t *t_us;
  float   *Pxx, *Pyy, *Coh;   // NHALF each -- outer PSD, inner PSD, coherence
  int      axOut, axIn;       // which signed axis the spectra were taken from
  char     tag[16];           // user label, e.g. "intact" / "crushed"
  bool     used;
};
Event   events[MAX_EVENTS];
int     keepHead=0, rejHead=0;      // independent rings, see pickSlot()
int     keepCount=0, rejCount=0;
uint32_t nextId=1;
uint32_t nRejClip=0, nRejNoise=0, nRejIncoh=0, nMissedBusy=0;
SemaphoreHandle_t evLock;

// Valid captures live in slots [0,KEEP_N); rejected ones in [KEEP_N,MAX).
// Separate rings, so a bad run evicts only other bad runs. This is the
// "keep the ones that matter, dump the rest" rule, made explicit rather
// than left to whichever event happened to arrive last.
static int pickSlot(bool valid){
  if(valid){ int s=keepHead; keepHead=(keepHead+1)%KEEP_N;
             if(keepCount<KEEP_N) keepCount++; return s; }
  int s=KEEP_N+rejHead; rejHead=(rejHead+1)%REJECT_N;
  if(rejCount<REJECT_N) rejCount++; return s;
}

// ==================== CAPTURE (core 1) ====================
static float ringOut[N_TOTAL][3], ringIn[N_TOTAL][3];   // signed, per axis
static float ringGyro[N_TOTAL][3];                       // deg/s, held latest
static float ringImuAccel[N_TOTAL][3];                   // g, held latest
static uint32_t ringT[N_TOTAL];
static int   rHead=0; static bool wrapped=false;

// FREE RUNNING. IRIS_20 required an ARM press before every strike, which is
// not how the instrument is used -- you cannot press a button on a phone at
// the moment a ball arrives. It now listens continuously. `running` is a
// PAUSE, for mounting and handling the helmet, not a per-strike arm.
volatile bool running=true;
bool sensorsReady=false;         // both channels required for a valid H(f)
volatile uint32_t lastCapMs=0;      // wall-clock refractory
volatile int      sinceCap=N_TOTAL; // fresh-sample refractory

// live headroom, for setting strike energy BEFORE recording anything
volatile float liveIn=0, liveOut=0, liveHeadIn=0, liveHeadOut=0;
static float liveAccIn=0, liveAccOut=0, liveAccHI=0, liveAccHO=0;
static uint32_t liveT=0;

// scratch for the DSP -- static so nothing allocates inside the capture path
static Spectra SP;
static float sxr[NFFT],sxi[NFFT],syr[NFFT],syi[NFFT],win[NFFT],scratch[N_TOTAL];
static int lastAxOut=0, lastAxIn=0;

static void setHitSide(Metrics *m, const float *shellResponse){
  // This is a coarse impact-zone estimate, not impact-point localisation.
  // This mounting's shell-normal Z response is often the largest component
  // even for a side strike. Use it to distinguish crown from side character,
  // then use the first pulse's horizontal X/Y component to name the side.
  // This rule is calibrated only for the documented C5/F/R/B/L test geometry.
  float ax=fabsf(shellResponse[0]), ay=fabsf(shellResponse[1]), az=fabsf(shellResponse[2]);
  float tangential=ax+ay, sum=tangential+az;
  if(sum<=1e-3f){
    m->hitConfidence=0;
    strcpy(m->hitSide,"direction uncertain");
    return;
  }
  float tangentialFraction=tangential/sum;
  if(tangentialFraction < HIT_TANGENTIAL_MIN){
    m->hitConfidence=az/sum;
    strcpy(m->hitSide,"crown/normal");
    return;
  }
  int axis=ax>=ay ? 0 : 1;
  float axisDominance=(axis==0 ? ax : ay)/(tangential+1e-3f);
  m->hitConfidence=0.5f*(tangentialFraction+axisDominance);
  // Contact side is inverse to the initial shell acceleration: a front hit
  // drives the shell toward +X, and a right hit drives it toward -Y.
  const char *side = axis==0 ? (shellResponse[0] > 0 ? "front" : "back")
                              : (shellResponse[1] > 0 ? "left"  : "right");
  float normal=az/(sum+1e-3f);
  snprintf(m->hitSide,sizeof(m->hitSide),"%s-%s",side, normal>0.25f?"normal":"oblique");
}

static void analyse(int base, Metrics *m){
  static float wo[N_TOTAL], wi[N_TOTAL];      // magnitude, for severity
  static float so[N_TOTAL], si_[N_TOTAL];     // signed dominant axis, spectra
  // dominant axis = the one with the biggest excursion about its own mean.
  // Chosen per sensor: the two are bonded at different angles, so the impact
  // does not arrive on the same axis of each.
  float mo[3]={0,0,0}, mi[3]={0,0,0};
  for(int i=0;i<N_TOTAL;i++){ int k=(base+i)%N_TOTAL;
    for(int a=0;a<3;a++){ mo[a]+=ringOut[k][a]/N_TOTAL; mi[a]+=ringIn[k][a]/N_TOTAL; } }
  float bo[3]={0,0,0}, bi[3]={0,0,0};
  for(int i=0;i<N_TOTAL;i++){ int k=(base+i)%N_TOTAL;
    for(int a=0;a<3;a++){
      float u=fabsf(ringOut[k][a]-mo[a]); if(u>bo[a]) bo[a]=u;
      float v=fabsf(ringIn [k][a]-mi[a]); if(v>bi[a]) bi[a]=v; } }
  int ao = (bo[0]>=bo[1]&&bo[0]>=bo[2])?0:((bo[1]>=bo[2])?1:2);
  int ai = (bi[0]>=bi[1]&&bi[0]>=bi[2])?0:((bi[1]>=bi[2])?1:2);
  lastAxOut=ao; lastAxIn=ai;
  for(int i=0;i<N_TOTAL;i++){
    int k=(base+i)%N_TOTAL;
    wo[i]=sqrtf(ringOut[k][0]*ringOut[k][0]+ringOut[k][1]*ringOut[k][1]
               +ringOut[k][2]*ringOut[k][2]);
    wi[i]=sqrtf(ringIn[k][0]*ringIn[k][0]+ringIn[k][1]*ringIn[k][1]
               +ringIn[k][2]*ringIn[k][2]);
    so[i]  = ringOut[k][ao];
    si_[i] = ringIn [k][ai];
  }
  float span=(ringT[(base+N_TOTAL-1)%N_TOTAL]-ringT[base])/1e6f;
  m->fs = (N_TOTAL-1)/(span>0?span:1);

  m->floorOut = mad_floor(wo,N_TOTAL,scratch);
  m->floorIn  = mad_floor(wi,N_TOTAL,scratch);
  float medO=0,medI=0;
  for(int i=0;i<N_TOTAL;i++){ medO+=wo[i]; medI+=wi[i]; }
  medO/=N_TOTAL; medI/=N_TOTAL;

  // *** THREE VIEWS OF THE SAME DATA, EACH FOR ONE JOB ***
  //  MAGNITUDE   severity. Rotation-invariant, so the answer does not change
  //              when the sensor is remounted at a new angle.
  //  SIGNED AXIS spectra. |a| rectifies -- negative half-cycles fold up and
  //              invent harmonics. Used for the FFT, never for peak g.
  //  PER-AXIS    clipping. Rails are per axis; the magnitude CANNOT reveal a
  //              clip, because clipping makes the magnitude SMALLER.
  m->peakOut=0; m->peakIn=0; int ip=0, ipo=0;
  m->clippedOut=false; m->clippedIn=false;
  for(int a=0;a<3;a++){ m->pkAxOut[a]=0; m->pkAxIn[a]=0; }
  for(int i=0;i<N_TOTAL;i++){
    int k=(base+i)%N_TOTAL;
    float a=fabsf(wo[i]-medO), b=fabsf(wi[i]-medI);
    if(a>m->peakOut){ m->peakOut=a; ipo=i; }
    if(b>m->peakIn){ m->peakIn=b; ip=i; }
    for(int ax=0;ax<3;ax++){
      float u=fabsf(ringOut[k][ax]); if(u>m->pkAxOut[ax]) m->pkAxOut[ax]=u;
      float v=fabsf(ringIn [k][ax]); if(v>m->pkAxIn [ax]) m->pkAxIn [ax]=v;
      if(u>=railOut) m->clippedOut=true;
      if(v>=railIn ) m->clippedIn =true;
    }
  }
  // headroom = worst axis as a fraction of its rail. THIS is the number to
  // watch, not the magnitude: |a| may read 97 g on a +-64 g part without any
  // axis clipping (up to 64*sqrt(3) = 110.9 g if the hit is spread over all
  // three), or it may read 78 g WITH an axis railed. Only this tells you.
  m->headOut=0; m->headIn=0;
  for(int a=0;a<3;a++){
    float fo=m->pkAxOut[a]/railOut, fi=m->pkAxIn[a]/railIn;
    if(fo>m->headOut) m->headOut=fo;
    if(fi>m->headIn ) m->headIn =fi;
  }
  m->snrOut = m->floorOut>0 ? m->peakOut/m->floorOut : 0;
  m->snrIn  = m->floorIn >0 ? m->peakIn /m->floorIn  : 0;

  // Find the initial shell response, not the later largest rebound. The first
  // pulse that reaches 25% of the local response peak preserves direction;
  // the largest pulse frequently reflects a Z-dominant shell ringdown.
  float preOut[3]={0,0,0};
  for(int i=0;i<N_PRE;i++){ int k=(base+i)%N_TOTAL; for(int a=0;a<3;a++) preOut[a]+=ringOut[k][a]/N_PRE; }
  int scanBeg=N_PRE-16, response=scanBeg, peakResponse=scanBeg; float responseMag=-1;
  int scanEnd=N_PRE+96; if(scanEnd>N_TOTAL) scanEnd=N_TOTAL;
  for(int i=scanBeg;i<scanEnd;i++){
    int k=(base+i)%N_TOTAL; float v[3];
    for(int a=0;a<3;a++) v[a]=ringOut[k][a]-preOut[a];
    float q=mag3(v); if(q>responseMag){responseMag=q;peakResponse=i;}
  }
  float responseGate=HIT_FIRST_RESPONSE_FRACTION*responseMag;
  for(int i=scanBeg;i<scanEnd;i++){
    int k=(base+i)%N_TOTAL; float v[3];
    for(int a=0;a<3;a++) v[a]=ringOut[k][a]-preOut[a];
    if(mag3(v)>=responseGate){response=i;break;}
  }
  float outerPulse[3]; int kop=(base+response)%N_TOTAL;
  for(int a=0;a<3;a++) outerPulse[a]=ringOut[kop][a]-preOut[a];
  setHitSide(m,outerPulse);

  m->gyroAvailable = gyroReady;
  m->peakGyroDps = 0; m->gyroAngleDeg = 0; m->gyroClipped=false;
  m->gyroHeadroom=0;
  for(int a=0;a<3;a++) m->pkGyro[a]=0;
  strcpy(m->rotation, gyroReady ? "LOW SHELL ROTATION" : "NO GYRO");
  if(gyroReady){
    float gyMean[3]={0,0,0};
    for(int i=0;i<N_TOTAL;i++){
      int k=(base+i)%N_TOTAL;
      for(int a=0;a<3;a++) gyMean[a]+=ringGyro[k][a]/N_TOTAL;
    }
    for(int i=0;i<N_TOTAL;i++){
      int k=(base+i)%N_TOTAL;
      float gx=ringGyro[k][0]-gyMean[0], gy=ringGyro[k][1]-gyMean[1],
            gz=ringGyro[k][2]-gyMean[2];
      float gm = sqrtf(gx*gx + gy*gy + gz*gz);
      if(gm>m->peakGyroDps) m->peakGyroDps=gm;
      for(int a=0;a<3;a++){
        float raw=fabsf(ringGyro[k][a]);
        if(raw>=GYRO_CLIP_DPS) m->gyroClipped=true;
        float frac=raw/GYRO_FULL_SCALE_DPS;
        if(frac>m->gyroHeadroom) m->gyroHeadroom=frac;
        float ga=fabsf(ringGyro[k][a]-gyMean[a]);
        if(ga>m->pkGyro[a]) m->pkGyro[a]=ga;
      }
    }
    if      (m->gyroClipped)         strcpy(m->rotation,"GYRO CLIPPED");
    else if (m->peakGyroDps >= 700) strcpy(m->rotation,"HIGH SHELL ROTATION");
    else if (m->peakGyroDps >= 300) strcpy(m->rotation,"MODERATE ROTATION");
  }

  // time-domain, on the inner (quiet) channel
  float thr=0.1f*m->peakIn; int i0=ip,i1=ip;
  while(i0>0        && fabsf(wi[i0]-medI)>thr) i0--;
  while(i1<N_TOTAL-1&& fabsf(wi[i1]-medI)>thr) i1++;
  m->tToPeak = (ringT[(base+ip)%N_TOTAL]-ringT[(base+N_PRE-1)%N_TOTAL])/1000.0f;
  m->dur10   = (ringT[(base+i1)%N_TOTAL]-ringT[(base+i0)%N_TOTAL])/1000.0f;
  if(gyroReady && !m->gyroClipped){
    float gyMean[3]={0,0,0};
    for(int i=0;i<N_TOTAL;i++){
      int k=(base+i)%N_TOTAL;
      for(int a=0;a<3;a++) gyMean[a]+=ringGyro[k][a]/N_TOTAL;
    }
    for(int i=i0;i<=i1;i++){
      int k=(base+i)%N_TOTAL;
      float gx=ringGyro[k][0]-gyMean[0], gy=ringGyro[k][1]-gyMean[1],
            gz=ringGyro[k][2]-gyMean[2];
      float gm = sqrtf(gx*gx + gy*gy + gz*gz);
      m->gyroAngleDeg += gm*(1.0f/m->fs);
    }
  }

  float dt=1.0f/m->fs, jerk=0, si=0;
  for(int i=1;i<N_TOTAL;i++){
    float a=fabsf(wi[i]-medI), p=fabsf(wi[i-1]-medI);
    float j=fabsf(a-p)/dt; if(j>jerk) jerk=j;
    float am=0.5f*(a+p);
    if(am>1.0f) si += powf(am,2.5f)*dt;      // Gadd Severity Index
  }
  m->jerk=jerk; m->gaddSI=si;
  m->hic = m->dur10>0 ? powf(m->peakIn,2.5f)*(m->dur10/1000.0f) : 0;

  // spectra, coherence, H(f) -- SIGNED axes, never the magnitude
  float uo=0,ui=0;
  for(int i=0;i<N_TOTAL;i++){ uo+=so[i]/N_TOTAL; ui+=si_[i]/N_TOTAL; }
  for(int i=0;i<N_TOTAL;i++){ so[i]-=uo; si_[i]-=ui; }
  welch_xy(so,si_,N_TOTAL,m->fs,&SP,sxr,sxi,syr,syi,win);
  m->eOutLo  =band_energy(SP.Pxx,SP.df,20,200);
  m->eOutBand=band_energy(SP.Pxx,SP.df,BAND_LO,BAND_HI);
  m->eOutHi  =band_energy(SP.Pxx,SP.df,600,1600);
  m->eInLo   =band_energy(SP.Pyy,SP.df,20,200);
  m->eInBand =band_energy(SP.Pyy,SP.df,BAND_LO,BAND_HI);
  m->eInHi   =band_energy(SP.Pyy,SP.df,600,1600);
  m->Hew = m->eOutBand>1e-20f ? sqrtf(m->eInBand/m->eOutBand) : 0;

  int nb=0,ng=0; float cs=0;
  for(int k=1;k<NHALF;k++){
    float f=k*SP.df;
    if(f<BAND_LO||f>=BAND_HI) continue;
    float c=coherence_at(&SP,k); cs+=c; nb++; if(c>=COH_MIN) ng++;
  }
  m->cohMean = nb? cs/nb : 0;
  m->cohFrac = nb? (float)ng/nb : 0;

  // The same measurement again, up in 800-1500 Hz. If the liner is behaving
  // as an isolator anywhere, it is up here -- and H2 < 1 < H is the direct
  // evidence that the 200-600 Hz band is below the resonance rather than
  // above it. Costs one extra pass over a spectrum that is already computed.
  float e2o=band_energy(SP.Pxx,SP.df,BAND2_LO,BAND2_HI);
  float e2i=band_energy(SP.Pyy,SP.df,BAND2_LO,BAND2_HI);
  m->Hew2 = e2o>1e-20f ? sqrtf(e2i/e2o) : 0;
  int nb2=0,ng2=0;
  for(int k=1;k<NHALF;k++){
    float f=k*SP.df;
    if(f<BAND2_LO||f>=BAND2_HI) continue;
    nb2++; if(coherence_at(&SP,k)>=COH_MIN) ng2++;
  }
  m->cohFrac2 = nb2? (float)ng2/nb2 : 0;

  // ---------------------- MOUNT DIAGNOSTIC ----------------------
  // The problem this exists to settle: on some strikes the INNER sensor
  // reads HIGHER than the outer and rails at 64 g, while the outer is only
  // at 75 g. A liner that AMPLIFIES is not impossible, but it is not what
  // an EPS liner is for, so the alternative has to be excluded first: that
  // the inner sensor's own mounting is ringing and the sensor is faithfully
  // reporting the ringing of its bracket rather than the motion of the liner.
  //
  // The two cases look identical in peak g and are trivially separable in
  // the spectrum:
  //   REAL transmitted energy  -> inner spectrum is broad, and COHERENT with
  //                               the outer, because the outer caused it.
  //   MOUNT resonance          -> a narrow line at the mount's own frequency,
  //                               NOT coherent with the outer, because the
  //                               outer did not cause it -- it only triggered
  //                               a structure that then rang on its own.
  //
  // Coherence at the inner's dominant frequency is the deciding number.
  // Q is corroboration, not proof, so it is reported either way.
  //
  // NOT evaluated on a clipped capture: flat-topping smears harmonics across
  // the whole spectrum and would manufacture exactly the sharp uncorrelated
  // peak this test looks for. Hit softer, then read this.
  // The resonance itself, from H(f). fPeakIn below is kept only as a
  // diagnostic -- it is contaminated by whatever the shell did.
  h_resonance(&SP, 100.0f, 1600.0f, COH_MIN,
              &m->fPeakH, &m->qH, &m->hPeakVal, &m->qUnresolved);

  int kpo = peak_bin(SP.Pxx, SP.df, 100.0f, 1600.0f);
  int kpi = peak_bin(SP.Pyy, SP.df, 100.0f, 1600.0f);
  m->fPeakOut = kpo>0 ? kpo*SP.df : 0;
  m->fPeakIn  = kpi>0 ? kpi*SP.df : 0;
  m->qIn      = kpi>0 ? peak_q(SP.Pyy,SP.df,kpi) : 0;
  m->cohAtPeakIn = kpi>0 ? coherence_at(&SP,kpi) : 0;
  m->mountSuspect = (kpi>0) && !m->clippedIn && !m->clippedOut
                    && (m->qIn > 6.0f) && (m->cohAtPeakIn < 0.4f)
                    && (m->peakIn > 0.8f*m->peakOut);
  m->note[0]=0;
  if(m->mountSuspect)
    snprintf(m->note,sizeof(m->note),"sharp %.0f Hz line, coh %.2f",
             m->fPeakIn, m->cohAtPeakIn);

  // ---------------------- VERDICT ----------------------
  // Deterministic thresholds. No model, no learning, no inference about a
  // person.
  //
  // *** THIS DOES NOT ASSESS CONCUSSION, AND MUST NOT SAY THAT IT DOES. ***
  // IRIS was founded on the finding that helmet-mounted sensors estimate
  // HEAD kinematics badly (SAGE 2017, ~298% error). The whole reframe was to
  // measure a HELMET property instead -- something a helmet sensor can
  // honestly measure. A concussion readout would throw that away and make a
  // medical claim from a shell accelerometer.
  //
  // Published Gadd SI thresholds (400 / 1000) are defined for HEAD
  // acceleration. Applying them to a helmet shell would be borrowing the
  // authority of a number without its meaning. Values on this rig run 5-100
  // for hammer strikes, so those thresholds would never fire anyway.
  //
  // Two separate, honest outputs:
  //   IMPACT  how hard the shell was hit, in g. A measurement.
  //   LINER   H(f) against a stored good-liner baseline. The actual product.
  m->valid = (m->snrIn>=8.0f) && !m->clippedIn && !m->clippedOut
             && (m->cohFrac>=0.25f);
  if(!m->valid){
    if(m->snrIn<8.0f)                    strcpy(m->verdict,"NO IMPACT");
    else if(m->clippedIn||m->clippedOut) strcpy(m->verdict,"CLIPPED");
    else                                 strcpy(m->verdict,"INCOHERENT");
    strcpy(m->liner,"--");
    m->hRatio=0; m->zScore=0;
    if(m->clippedIn && !m->clippedOut && !m->note[0])
      strcpy(m->note,"INNER railed, outer did not");
    return;
  }
  // A capture at 90% of rail is still valid, but the next slightly harder
  // strike will not be. Say so while it is still a warning.
  m->nearRail = (m->headIn > 0.85f) || (m->headOut > 0.85f);
  if      (m->peakOut <  40) strcpy(m->verdict,"LIGHT IMPACT");
  else if (m->peakOut < 100) strcpy(m->verdict,"MODERATE IMPACT");
  else                       strcpy(m->verdict,"HEAVY IMPACT");

  // Liner state, as a z-score against the good-liner distribution. A crushed
  // liner isolates LESS, so H rises. The SD is floored at 5% of the mean:
  // five captures that happen to agree closely would otherwise make every
  // later strike a twenty-sigma outlier, which is a property of the small
  // sample, not of the helmet.
  if(baseN < 5 || baseH <= 0){ strcpy(m->liner,"NO BASELINE"); m->hRatio=0; m->zScore=0; }
  else {
    float sd = baseSD; float fl = 0.05f*baseH; if(sd<fl) sd=fl;
    m->hRatio = m->Hew/baseH;
    m->zScore = (m->Hew-baseH)/sd;
    if      (m->zScore < 2.0f) strcpy(m->liner,"LINER OK");
    else if (m->zScore < 4.0f) strcpy(m->liner,"LINER SUSPECT");
    else                       strcpy(m->liner,"LINER DEGRADED");
  }
}

static void storeEvent(int base, const Metrics *m){
  xSemaphoreTake(evLock, portMAX_DELAY);
  Event *e=&events[pickSlot(m->valid)];
  e->id=nextId++; e->epoch_ms=millis(); e->m=*m; e->used=true;
  e->axOut=lastAxOut; e->axIn=lastAxIn;
  strcpy(e->tag,"untagged");   // slot reuse must not inherit the old label
  for(int i=0;i<N_TOTAL;i++){
    int k=(base+i)%N_TOTAL;
    for(int a=0;a<3;a++){
      e->aOut[3*i+a]=ringOut[k][a];
      e->aIn[3*i+a]=ringIn[k][a];
      if(e->gyro) e->gyro[3*i+a]=ringGyro[k][a];
      if(e->imuAccel) e->imuAccel[3*i+a]=ringImuAccel[k][a];
    }
    e->t_us[i]=ringT[k]-ringT[base];
  }
  // Keep the evidence, not just the conclusion. 3 KB per event.
  if(e->Pxx) for(int k=0;k<NHALF;k++){
    e->Pxx[k]=SP.Pxx[k]; e->Pyy[k]=SP.Pyy[k]; e->Coh[k]=coherence_at(&SP,k); }
  xSemaphoreGive(evLock);
}

// ---------------------------------------------------------------------
// PACING.  IRIS_20 spun on micros() until the next sample was due. That is
// accurate, and it is also a heater: reading both sensors takes ~50 us of
// each 312 us period, so ~84% of core 1 was burned doing nothing. Worse, a
// spin loop never yields, so the FreeRTOS idle task on core 1 never ran --
// and the idle task is what feeds the task watchdog and lets the CPU
// clock-gate. That is why the board got hot and why the page would not load.
//
// A hardware timer now fires every SAMPLE_US and gives a BINARY semaphore.
// The task BLOCKS on it, so between samples the core is genuinely idle.
// Same cadence, better jitter (hardware, not software), ~84% less work.
//
// Binary, not counting, on purpose: if a sample is ever late the tick is
// DROPPED rather than queued. A queue would let the task "catch up" by
// sampling back-to-back, which silently corrupts the time base -- the one
// thing an FFT cannot tolerate. Dropped ticks are counted, not hidden.
//
// A GPTimer, not esp_timer: on Arduino, esp_timer dispatches from a task at
// priority 22 and the Wi-Fi task sits at 23, above it. Every radio burst
// would have pushed the tick late.
// ---------------------------------------------------------------------
SemaphoreHandle_t sampleSem = NULL;
hw_timer_t *sampleTimer = NULL;
volatile uint32_t missedTicks = 0;
// Ticks the timer fired while analyse()+storeEvent() were running. These are
// EXPECTED -- the FFT and the PSRAM copy take ~100 ms, during which nothing
// is sampled, and 100 ms at 3205 Hz is ~320 ticks. Lumping them in with real
// overruns made a healthy board report "2069 missed ticks" and look broken.
// Only (missedTicks - missedInAnalysis) means the sampler could not keep up.
volatile uint32_t missedInAnalysis = 0;

void IRAM_ATTR onSampleTick(){
  BaseType_t hp = pdFALSE;
  if(xSemaphoreGiveFromISR(sampleSem,&hp) != pdTRUE) missedTicks++;
  if(hp) portYIELD_FROM_ISR();
}

// The Arduino-ESP32 timer API changed shape between 2.x and 3.x and the two
// do not compile against each other. Guarding it here means this sketch
// builds on whichever board package is installed, instead of failing with an
// error that looks like the student's fault.
static bool startSampleTimer(){
#if ESP_ARDUINO_VERSION_MAJOR >= 3
  sampleTimer = timerBegin(1000000);                 // 1 MHz -> ticks are us
  if(!sampleTimer) return false;
  timerAttachInterrupt(sampleTimer,&onSampleTick);
  timerAlarm(sampleTimer,SAMPLE_US,true,0);
#else
  sampleTimer = timerBegin(0,80,true);               // 80 MHz/80 = 1 MHz
  if(!sampleTimer) return false;
  timerAttachInterrupt(sampleTimer,&onSampleTick,true);
  timerAlarmWrite(sampleTimer,SAMPLE_US,true);
  timerAlarmEnable(sampleTimer);
#endif
  return true;
}
static inline bool waitTick(){
  return xSemaphoreTake(sampleSem, pdMS_TO_TICKS(100)) == pdTRUE;
}

static inline void liveUpdate(const float *o,const float *in){
  float a=mag3(o), b=mag3(in);
  if(a>liveAccOut) liveAccOut=a;
  if(b>liveAccIn ) liveAccIn =b;
  for(int i=0;i<3;i++){
    float fo=fabsf(o[i])/railOut, fi=fabsf(in[i])/railIn;
    if(fo>liveAccHO) liveAccHO=fo;
    if(fi>liveAccHI) liveAccHI=fi;
  }
  uint32_t now=millis();
  if(now-liveT>=500){                 // publish and restart the window
    liveOut=liveAccOut; liveIn=liveAccIn;
    liveHeadOut=liveAccHO; liveHeadIn=liveAccHI;
    liveAccOut=liveAccIn=liveAccHO=liveAccHI=0; liveT=now;
  }
}

void captureTask(void *pv){
  float o[3], in[3];
  uint32_t sampleNo=0;
  if(!startSampleTimer()){
    Serial.println(F("*** sample timer would not start -- no capture possible"));
    vTaskDelete(NULL);
  }
  Serial.printf("  sample timer on core %d: %d us (%.0f Hz)\n",
                xPortGetCoreID(), SAMPLE_US, 1e6f/SAMPLE_US);
  for(;;){
    if(!waitTick()){ Serial.println(F("[capture] sample timer stalled")); continue; }

    if(!readOuter(o)) { o[0]=o[1]=o[2]=0; }
    if(!readInner(in)){ in[0]=in[1]=in[2]=0; }
    if((sampleNo++ % GYRO_POLL_DIV)==0) pollImu();
    for(int a=0;a<3;a++){ ringOut[rHead][a]=o[a]; ringIn[rHead][a]=in[a]; }
    for(int a=0;a<3;a++) ringGyro[rHead][a]=gyroLatest[a];
    for(int a=0;a<3;a++) ringImuAccel[rHead][a]=imuAccelLatest[a];
    ringT[rHead]=micros();
    int last=rHead;
    rHead=(rHead+1)%N_TOTAL; if(rHead==0) wrapped=true;
    if(sinceCap<N_TOTAL) sinceCap++;
    liveUpdate(o,in);

    if(!wrapped) continue;
    float trig = trigOnInner ? mag3(ringIn[last]) : mag3(ringOut[last]);
    if(trig <= trigThreshold) continue;

    // Two independent refractory guards. Without them the ringdown of the
    // strike just recorded re-triggers on itself and the device reports an
    // echo as a second impact. sinceCap is the one that actually matters:
    // it guarantees the pre-trigger window is fresh data, not the tail of
    // the previous capture. The wall clock also covers hand-handling.
    if(!running || sinceCap < N_PRE || (millis()-lastCapMs) < REFRACTORY_MS){
      if(running) nMissedBusy++;
      continue;
    }

    // fill the post-trigger window, still paced
    for(int i=0;i<N_TOTAL-N_PRE;i++){
      waitTick();
      if(!readOuter(o)) { o[0]=o[1]=o[2]=0; }
      if(!readInner(in)){ in[0]=in[1]=in[2]=0; }
      if((sampleNo++ % GYRO_POLL_DIV)==0) pollImu();
      for(int a=0;a<3;a++){ ringOut[rHead][a]=o[a]; ringIn[rHead][a]=in[a]; }
      for(int a=0;a<3;a++) ringGyro[rHead][a]=gyroLatest[a];
      for(int a=0;a<3;a++) ringImuAccel[rHead][a]=imuAccelLatest[a];
      ringT[rHead]=micros();
      rHead=(rHead+1)%N_TOTAL;
    }
    uint32_t mBefore = missedTicks;
    Metrics m; analyse(rHead,&m); storeEvent(rHead,&m);
    missedInAnalysis += (missedTicks - mBefore);   // deaf-by-design, not a fault
    if(!m.valid){
      if(m.clippedIn||m.clippedOut) nRejClip++;
      else if(m.snrIn<8.0f)         nRejNoise++;
      else                          nRejIncoh++;
    }
    lastCapMs=millis(); sinceCap=0;
    // analyse() takes ~100 ms; the timer kept firing into a full binary
    // semaphore the whole time. Clear the one stale tick so the next sample
    // is paced from now, not from a tick that fired during the FFT.
    xSemaphoreTake(sampleSem,0);
  }
}

// ====================== USB TRANSPORT (core 0) ======================
// The ESP never hosts a page in this build. A laptop bridge owns the USB
// serial connection and exposes the same API to its local network, so a
// phone can use the dashboard without competing with the sample clock.
//
// Request:  GET STATUS | GET EVENTS | GET LIVE | GET WAVE <id> |
//           GET SPEC <id> | GET CSV <id|ALL>
//           SET RUN <0|1> | SET THR <g> | SET TAG <id> <label> |
//           SET BASELINE <MANUAL mean sd n|SEED|CLEAR>
// Response: @BEGIN <kind>, zero or more @DATA/@ROW lines, then @END.
// Only this core writes serial after boot; core 1 never serializes event data.

static int findEvent(uint32_t id){
  for(int i=0;i<MAX_EVENTS;i++) if(events[i].used && events[i].id==id) return i;
  return -1;
}

static int orderEvents(int *idx){
  int n=0;
  for(int i=0;i<MAX_EVENTS;i++) if(events[i].used) idx[n++]=i;
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++)
    if(events[idx[j]].id > events[idx[i]].id){ int t=idx[i]; idx[i]=idx[j]; idx[j]=t; }
  return n;
}

static float medianInnerPeak(){
  float v[MAX_EVENTS]; int n=0;
  for(int i=0;i<MAX_EVENTS;i++)
    if(events[i].used && events[i].m.valid && events[i].m.fPeakH>0)
      v[n++]=events[i].m.fPeakH;
  for(int i=1;i<n;i++){ float key=v[i]; int j=i-1;
    while(j>=0 && v[j]>key){v[j+1]=v[j];j--;} v[j+1]=key; }
  return n ? ((n&1)?v[n/2]:0.5f*(v[n/2-1]+v[n/2])) : 0;
}

static String jsonText(const char *s){
  String out;
  for(; *s; ++s){
    if(*s=='\\' || *s=='\"') out+='\\';
    if(*s=='\n' || *s=='\r') out+=' ';
    else out+=*s;
  }
  return out;
}

static void protoBegin(const char *kind){ Serial.printf("@BEGIN %s\n",kind); }
static void protoEnd(){ Serial.println(F("@END")); }
static void protoError(const char *message){
  protoBegin("ERROR"); Serial.print(F("@DATA {\"error\":\""));
  Serial.print(jsonText(message)); Serial.println(F("\"}")); protoEnd();
}
static void protoData(const String &s){ Serial.print(F("@DATA ")); Serial.println(s); }
static void protoRow(const String &s){ Serial.print(F("@ROW ")); Serial.println(s); }

static String statusJson(){
  return String("{\"running\":")+(running?1:0)+",\"events\":"+(keepCount+rejCount)
    +",\"keep\":"+keepCount+",\"rej\":"+rejCount
    +",\"thr\":"+String(trigThreshold,1)
    +",\"mode\":\""+(outerIsKX?"KX+KX":"ADXL+KX")+"\""
    +",\"sensorsReady\":"+String(sensorsReady?1:0)
    +",\"gyro\":"+String(gyroReady?1:0)
    +",\"imu\":\"LSM6DSV16X\""
    +",\"railOut\":"+String(railOut,0)
    +",\"psram\":"+String(ESP.getFreePsram())
    +",\"baseH\":"+String(baseH,4)+",\"baseSD\":"+String(baseSD,4)
    +",\"baseN\":"+baseN+",\"rejClip\":"+nRejClip
    +",\"rejNoise\":"+nRejNoise+",\"rejIncoh\":"+nRejIncoh
    +",\"missedReal\":"+(missedTicks-missedInAnalysis)
    +",\"missedFft\":"+missedInAnalysis
    +",\"fInMed\":"+String(medianInnerPeak(),0)
    +",\"band2\":\""+String(BAND2_LO,0)+"-"+String(BAND2_HI,0)+"\""
    +",\"winLo\":"+String(STRIKE_LO,0)+",\"winHi\":"+String(STRIKE_HI,0)
    +",\"tempC\":"+String(temperatureRead(),1)+"}";
}

static String eventJson(int idx){
  Event *e=&events[idx]; Metrics *m=&e->m;
  return String("{\"id\":")+e->id+",\"t\":"+e->epoch_ms
    +",\"tag\":\""+jsonText(e->tag)+"\""
    +",\"verdict\":\""+jsonText(m->verdict)+"\""
    +",\"liner\":\""+jsonText(m->liner)+"\""
    +",\"note\":\""+jsonText(m->note)+"\""
    +",\"hitSide\":\""+jsonText(m->hitSide)+"\""
    +",\"hitConf\":"+String(m->hitConfidence,2)
    +",\"gyro\":"+String(m->gyroAvailable?1:0)
    +",\"rot\":\""+jsonText(m->rotation)+"\""
    +",\"peakGyro\":"+String(m->peakGyroDps,0)
    +",\"gyroAngle\":"+String(m->gyroAngleDeg,2)
    +",\"gyroClip\":"+String(m->gyroClipped?1:0)
    +",\"hRatio\":"+String(m->hRatio,3)+",\"z\":"+String(m->zScore,2)
    +",\"valid\":"+String(m->valid?1:0)
    +",\"peakOut\":"+String(m->peakOut,2)+",\"peakIn\":"+String(m->peakIn,2)
    +",\"snrIn\":"+String(m->snrIn,0)+",\"fs\":"+String(m->fs,0)
    +",\"dur10\":"+String(m->dur10,2)+",\"jerk\":"+String(m->jerk,0)
    +",\"si\":"+String(m->gaddSI,1)+",\"H\":"+String(m->Hew,3)
    +",\"H2\":"+String(m->Hew2,3)+",\"cohFrac2\":"+String(m->cohFrac2,2)
    +",\"coh\":"+String(m->cohMean,3)+",\"cohFrac\":"+String(m->cohFrac,2)
    +",\"fPeakOut\":"+String(m->fPeakOut,0)+",\"fPeakIn\":"+String(m->fPeakIn,0)
    +",\"qIn\":"+String(m->qIn,1)+",\"cohPk\":"+String(m->cohAtPeakIn,2)
    +",\"fH\":"+String(m->fPeakH,0)+",\"qHres\":"+String(m->qH,1)
    +",\"hPk\":"+String(m->hPeakVal,2)+",\"qUnres\":"+String(m->qUnresolved?1:0)
    +",\"mount\":"+String(m->mountSuspect?1:0)
    +",\"clip\":"+String((m->clippedIn||m->clippedOut)?1:0)
    +",\"clipIn\":"+String(m->clippedIn?1:0)+",\"clipOut\":"+String(m->clippedOut?1:0)
    +",\"nearRail\":"+String(m->nearRail?1:0)
    +",\"inWindow\":"+String((m->peakOut>=STRIKE_LO&&m->peakOut<=STRIKE_HI)?1:0)
    +",\"headIn\":"+String(m->headIn,2)+",\"headOut\":"+String(m->headOut,2)
    +",\"axIn\":["+String(m->pkAxIn[0],1)+","+String(m->pkAxIn[1],1)+","+String(m->pkAxIn[2],1)+"]"
    +",\"axOut\":["+String(m->pkAxOut[0],1)+","+String(m->pkAxOut[1],1)+","+String(m->pkAxOut[2],1)+"]"
    +",\"gyAx\":["+String(m->pkGyro[0],0)+","+String(m->pkGyro[1],0)+","+String(m->pkGyro[2],0)+"]}";
}

static void sendEvents(){
  String payload="["; int idx[MAX_EVENTS];
  xSemaphoreTake(evLock,portMAX_DELAY); int n=orderEvents(idx);
  for(int i=0;i<n;i++){ if(i) payload+=","; payload+=eventJson(idx[i]); }
  xSemaphoreGive(evLock); payload+="]";
  protoBegin("JSON"); protoData(payload); protoEnd();
}

static void sendWave(uint32_t id){
  xSemaphoreTake(evLock,portMAX_DELAY); int idx=findEvent(id);
  if(idx<0){ xSemaphoreGive(evLock); protoError("no such event"); return; }
  Event *e=&events[idx]; String b;
  protoBegin("JSON");
  b="{\"id\":"+String(e->id)+",\"fs\":"+String(e->m.fs,0)+",\"axOut\":"+String(e->axOut)
    +",\"axIn\":"+String(e->axIn)+",\"zoomStart\":"+String(N_PRE-ZOOM_PRE)+",\"ovDec\":5,\"ov_out\":[";
  for(int i=0;i<N_TOTAL;i+=5){ if(i) b+=","; const float *o=&e->aOut[3*i]; b+=String(mag3(o),2); if(b.length()>600){protoData(b);b="";} }
  b+= "],\"ov_in\":[";
  for(int i=0;i<N_TOTAL;i+=5){ if(i) b+=","; const float *in=&e->aIn[3*i]; b+=String(mag3(in),2); if(b.length()>600){protoData(b);b="";} }
  int z0=N_PRE-ZOOM_PRE; if(z0<0) z0=0; b+= "],\"z_out\":[";
  for(int i=0;i<ZOOM_N;i++){ if(i) b+=","; b+=String(e->aOut[3*(z0+i)+e->axOut],2); if(b.length()>600){protoData(b);b="";} }
  b+= "],\"z_in\":[";
  for(int i=0;i<ZOOM_N;i++){ if(i) b+=","; b+=String(e->aIn[3*(z0+i)+e->axIn],2); if(b.length()>600){protoData(b);b="";} }
  b+="]}"; protoData(b); protoEnd(); xSemaphoreGive(evLock);
}

static void sendSpec(uint32_t id){
  xSemaphoreTake(evLock,portMAX_DELAY); int idx=findEvent(id);
  if(idx<0){ xSemaphoreGive(evLock); protoError("no such event"); return; }
  Event *e=&events[idx]; String b;
  protoBegin("JSON"); b="{\"id\":"+String(e->id)+",\"df\":"+String(e->m.fs/NFFT,4)
    +",\"bandLo\":"+String(BAND_LO,0)+",\"bandHi\":"+String(BAND_HI,0)+",\"cohMin\":"+String(COH_MIN,2)+",\"out\":[";
  for(int k=1;k<NHALF;k++){ if(k>1) b+=","; b+=String(e->Pxx[k],8); if(b.length()>600){protoData(b);b="";} }
  b+= "],\"in\":[";
  for(int k=1;k<NHALF;k++){ if(k>1) b+=","; b+=String(e->Pyy[k],8); if(b.length()>600){protoData(b);b="";} }
  b+= "],\"coh\":[";
  for(int k=1;k<NHALF;k++){ if(k>1) b+=","; b+=String(e->Coh[k],3); if(b.length()>600){protoData(b);b="";} }
  b+="]}"; protoData(b); protoEnd(); xSemaphoreGive(evLock);
}

static void csvHeader(int idx){
  Event *e=&events[idx]; Metrics *m=&e->m;
  protoRow("# HELMET-LINK event "+String(e->id)+" tag,"+String(e->tag));
  protoRow("# fs_Hz,"+String(m->fs,1));
  protoRow("# verdict,"+String(m->verdict)+"; liner,"+String(m->liner));
  protoRow("# peak_out_g,"+String(m->peakOut,3)+"; peak_in_g,"+String(m->peakIn,3));
  protoRow("# H_energy_weighted,"+String(m->Hew,4)+"; H_vs_baseline_z,"+String(m->zScore,2));
  protoRow("# hit_side_approx,"+String(m->hitSide)+"; confidence,"+String(m->hitConfidence,2));
  protoRow("# rotation,"+String(m->rotation)+"; peak_gyro_dps,"+String(m->peakGyroDps,1)+"; approx_angle_deg,"+String(m->gyroAngleDeg,2));
  protoRow("# axis_convention," AXIS_NOTE);
  protoRow("# spectra_axis_out,"+String(e->axOut)+"; spectra_axis_in,"+String(e->axIn));
  protoRow("# clipped,"+String((m->clippedIn||m->clippedOut)?1:0)+"; coherent_fraction,"+String(m->cohFrac,3));
  protoRow("i,t_ms,ox,oy,oz,ix,iy,iz,gx_dps,gy_dps,gz_dps,lsx_g,lsy_g,lsz_g,a_out_g,a_in_g,gyro_dps,lsm_accel_g");
}

static void csvBody(int idx){
  Event *e=&events[idx];
  for(int i=0;i<N_TOTAL;i++){
    const float *o=&e->aOut[3*i], *in=&e->aIn[3*i], *g=&e->gyro[3*i], *a=&e->imuAccel[3*i];
    protoRow(String(i)+","+String(e->t_us[i]/1000.0f,3)+","+String(o[0],3)+","+String(o[1],3)+","+String(o[2],3)+","+String(in[0],3)+","+String(in[1],3)+","+String(in[2],3)+","+String(g[0],2)+","+String(g[1],2)+","+String(g[2],2)+","+String(a[0],3)+","+String(a[1],3)+","+String(a[2],3)+","+String(mag3(o),3)+","+String(mag3(in),3)+","+String(mag3(g),2)+","+String(mag3(a),3));
  }
}

static void sendCsv(uint32_t id, bool all){
  bool wasRunning=running; running=false; protoBegin("CSV");
  xSemaphoreTake(evLock,portMAX_DELAY);
  if(all){ int idx[MAX_EVENTS], n=orderEvents(idx); for(int i=0;i<n;i++){ if(i) protoRow(""); csvHeader(idx[i]); csvBody(idx[i]); } }
  else { int idx=findEvent(id); if(idx<0){ xSemaphoreGive(evLock); protoEnd(); running=wasRunning; protoError("no such event"); return; } csvHeader(idx); csvBody(idx); }
  xSemaphoreGive(evLock); protoEnd(); running=wasRunning;
}

static void saveBaseline(){ prefs.begin("iris",false); prefs.putFloat("baseH",baseH); prefs.putFloat("baseSD",baseSD); prefs.putInt("baseN",baseN); prefs.end(); }
static void loadBaseline(){ prefs.begin("iris",true); baseH=prefs.getFloat("baseH",SEEDED_BASE_H); baseSD=prefs.getFloat("baseSD",SEEDED_BASE_SD); baseN=prefs.getInt("baseN",SEEDED_BASE_N); prefs.end(); }
static String setBaseline(const String &arg){
  if(arg=="CLEAR"){baseH=-1;baseSD=0;baseN=0;saveBaseline();return "baseline cleared";}
  if(arg=="SEED"){baseH=SEEDED_BASE_H;baseSD=SEEDED_BASE_SD;baseN=SEEDED_BASE_N;saveBaseline();return "seeded baseline restored";}
  if(arg=="CURRENT")
    return "blocked: CURRENT mixes captures; use a reviewed MANUAL baseline";
  if(!arg.startsWith("MANUAL "))
    return "baseline needs MANUAL mean sd n, SEED, or CLEAR";

  String values=arg.substring(7); values.trim();
  int p1=values.indexOf(' '), p2=p1<0 ? -1 : values.indexOf(' ',p1+1);
  if(p1<0 || p2<0 || values.indexOf(' ',p2+1)>=0)
    return "manual baseline format: MANUAL mean sd n";
  float mean=values.substring(0,p1).toFloat();
  float sd=values.substring(p1+1,p2).toFloat();
  int n=values.substring(p2+1).toInt();
  if(!isfinite(mean) || !isfinite(sd) || mean<=0 || sd<=0 || n<5)
    return "manual baseline needs mean>0, sd>0, n>=5";
  baseH=mean; baseSD=sd; baseN=n; saveBaseline();
  return "reviewed manual baseline stored: H="+String(baseH,4)+" sd="+String(baseSD,4)+" n="+String(baseN);
}

static void handleCommand(String cmd){
  cmd.trim();
  if(cmd=="GET STATUS"){protoBegin("JSON");protoData(statusJson());protoEnd();return;}
  if(cmd=="GET LIVE"){protoBegin("JSON");protoData(String("{\"in\":")+String(liveIn,1)+",\"out\":"+String(liveOut,1)+",\"headIn\":"+String(liveHeadIn,3)+",\"headOut\":"+String(liveHeadOut,3)+"}");protoEnd();return;}
  if(cmd=="GET EVENTS"){sendEvents();return;}
  if(cmd.startsWith("GET WAVE ")){sendWave(cmd.substring(9).toInt());return;}
  if(cmd.startsWith("GET SPEC ")){sendSpec(cmd.substring(9).toInt());return;}
  if(cmd=="GET CSV ALL"){sendCsv(0,true);return;}
  if(cmd.startsWith("GET CSV ")){sendCsv(cmd.substring(8).toInt(),false);return;}
  if(cmd.startsWith("SET RUN ")){running=sensorsReady&&cmd.substring(8).toInt()!=0;protoBegin("TEXT");protoData(running?"running":"paused");protoEnd();return;}
  if(cmd.startsWith("SET THR ")){float v=cmd.substring(8).toFloat();if(v>0)trigThreshold=v;protoBegin("TEXT");protoData(String(trigThreshold,1));protoEnd();return;}
  if(cmd.startsWith("SET TAG ")){int sp=cmd.indexOf(' ',8);if(sp<0){protoError("tag needs id and label");return;}int idx=findEvent(cmd.substring(8,sp).toInt());if(idx<0){protoError("no such event");return;}xSemaphoreTake(evLock,portMAX_DELAY);strlcpy(events[idx].tag,cmd.substring(sp+1).c_str(),sizeof(events[idx].tag));xSemaphoreGive(evLock);protoBegin("TEXT");protoData("ok");protoEnd();return;}
  if(cmd.startsWith("SET BASELINE ")){protoBegin("TEXT");protoData(setBaseline(cmd.substring(13)));protoEnd();return;}
  protoError("unknown command");
}

void transportTask(void *pv){
  char line[128]; size_t n=0;
  for(;;){
    while(Serial.available()){
      char c=(char)Serial.read();
      if(c=='\r') continue;
      if(c=='\n'){ line[n]=0; if(n) handleCommand(String(line)); n=0; }
      else if(n<sizeof(line)-1) line[n++]=c;
      else n=0;
    }
    vTaskDelay(1);
  }
}

// ============================ SETUP ============================
void setup(){
  Serial.begin(921600);
  delay(400);
  // 240 MHz is performance this workload does not need and the XIAO cannot
  // cool. Capture needs ~50 us of work per 312 us period; at 160 MHz that is
  // ~75 us, still under a quarter of the budget. If `missed` ever climbs off
  // zero in the heartbeat, put this back to 240.
  setCpuFrequencyMhz(160);
  Serial.println(F("\n=== HELMET-LINK 36 Serial Bridge + LSM6DSV16X ==="));
  Serial.printf("  CPU %u MHz\n", getCpuFrequencyMhz());
  Serial.println(F("  axes: " AXIS_NOTE));

  if(!psramFound()){
    Serial.println(F("*** NO PSRAM. Enable it: Tools > PSRAM > OPI PSRAM"));
    Serial.println(F("    Without it there is nowhere to keep captures."));
  }
  for(int i=0;i<MAX_EVENTS;i++){
    events[i].aOut=(float*)ps_malloc(3*N_TOTAL*sizeof(float));
    events[i].aIn =(float*)ps_malloc(3*N_TOTAL*sizeof(float));
    events[i].gyro=(float*)ps_malloc(3*N_TOTAL*sizeof(float));
    events[i].imuAccel=(float*)ps_malloc(3*N_TOTAL*sizeof(float));
    events[i].t_us=(uint32_t*)ps_malloc(N_TOTAL*sizeof(uint32_t));
    events[i].Pxx =(float*)ps_malloc(NHALF*sizeof(float));
    events[i].Pyy =(float*)ps_malloc(NHALF*sizeof(float));
    events[i].Coh =(float*)ps_malloc(NHALF*sizeof(float));
    events[i].used=false; events[i].tag[0]=0;
    if(!events[i].aOut||!events[i].aIn||!events[i].gyro||!events[i].imuAccel||!events[i].t_us
       ||!events[i].Pxx||!events[i].Pyy||!events[i].Coh){
      Serial.printf("*** PSRAM alloc failed at event %d\n",i); break; }
  }
  Serial.printf("  PSRAM free after alloc: %u bytes\n",ESP.getFreePsram());
  evLock = xSemaphoreCreateMutex();

  loadBaseline();
  if(baseN>=5) Serial.printf("  baseline from NVS: H = %.4f +- %.4f  (n=%d)\n",
                             baseH,baseSD,baseN);
  else         Serial.println(F("  no stored baseline -- no liner judgement until one is set"));

  pinMode(CS_OUT,OUTPUT); digitalWrite(CS_OUT,HIGH);
  pinMode(CS_IN, OUTPUT); digitalWrite(CS_IN, HIGH);
  pinMode(CS_LSM,OUTPUT); digitalWrite(CS_LSM,HIGH);
  SPI.begin(PIN_SCK,PIN_MISO,PIN_MOSI,-1);

  // --- SPI bring-up order is load-bearing. Measured on this rig: a KX134
  // that has never been initialised loses the first transaction following
  // LSM6 traffic and returns 0x84 where 0x46 is expected. configImu() used
  // to run here, so kxIn.begin() was that first transaction: it failed,
  // okIn went false, sensorsReady went false and capture was parked. That
  // is the "inner KX134 NOT FOUND" with no impacts ever recorded, on
  // hardware where every part was healthy. Once the KX is configured the
  // effect does not reproduce (HELMET_LINK_31/32), so sampled data was
  // never affected -- this was only ever a bring-up fault.
  // Accelerometers first, on a bus nothing else has touched. IMU last.
  okIn = kxIn.begin(SPI,SET_KX,CS_IN);
  if(!okIn){
    delay(5);
    okIn = kxIn.begin(SPI,SET_KX,CS_IN);   // one retry: a single lost
                                           // transaction must never park capture
    if(okIn) Serial.println(F("  inner KX134 answered on retry"));
  }
  if(okIn) configKX(kxIn);
  Serial.printf("  inner KX134   %s   rail +-%.0f g\n", okIn?"ready":"NOT FOUND", railIn);
  probeOuter();

  configImu();          // IMU LAST, once both accelerometers are configured

  if(outerIsKX)
    Serial.println(F("  both channels are KX134: matched noise floors, which\n"
                     "  is what H(f) has needed all along."));
  sensorsReady = okOut && okIn;
  if(!sensorsReady){
    running=false;
    Serial.println(F("*** SENSOR FAULT: capture is PAUSED. H(f) requires BOTH outer and inner accelerometers."));
    Serial.println(F("    Check the inner KX134 power, common GND, shared SPI lines, and CS on D1/GPIO2."));
  }

  // resting offsets -- hold still
  Serial.println(F("  measuring offsets, hold still 2 s..."));
  double so[3]={0,0,0}, si[3]={0,0,0}; int n=0;
  uint32_t t0=millis();
  while(millis()-t0<2000){
    float o[3],in[3];
    if(readOuter(o)&&readInner(in)){
      for(int i=0;i<3;i++){ so[i]+=o[i]; si[i]+=in[i]; } n++; }
    delay(2);
  }
  if(n) for(int i=0;i<3;i++){ offOut[i]=so[i]/n; offIn[i]=si[i]/n; }
  Serial.printf("  offsets out %.2f %.2f %.2f  in %.2f %.2f %.2f\n",
                offOut[0],offOut[1],offOut[2],offIn[0],offIn[1],offIn[2]);

  Serial.println(F("  USB dashboard mode: start the laptop bridge, then open its URL."));
  Serial.println(F("  Wi-Fi, HTTP and the captive portal are intentionally disabled."));

  // The semaphore must exist before the task does; the task starts its own
  // timer once running, so the interrupt is allocated on core 1.
  sampleSem = xSemaphoreCreateBinary();

  // Core 0 = serial transport, priority 1. Core 1 = capture + DSP,
  // priority 5. The dashboard never shares the sampler's CPU core.
  xTaskCreatePinnedToCore(transportTask,"transport",6144,NULL,1,NULL,0);
  xTaskCreatePinnedToCore(captureTask,"capture", 8192,NULL,5,NULL,1);
}

void loop(){ vTaskDelay(portMAX_DELAY); }
