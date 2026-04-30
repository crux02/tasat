#include <Arduino.h>
#include <ESP32Servo.h>
#include <Wire.h>
#include <math.h>


const int PIN_SERVO      = 15;
const int IN1 = 14, IN2 = 27, ENA = 13;
const int IN3 = 26, IN4 = 25, ENB = 12;
const int ENC_IZQ_CLK   = 32, ENC_IZQ_DT = 34;
const int ENC_DER_CLK   = 33, ENC_DER_DT = 35;

const float L            = 0.185f;
const float ANCHO_VIA    = 0.16f;
const float WHEEL_RADIUS = 0.0335f;
const float PPR          = 1800.0f;

const int SERVO_CENTRO    = 90;
const int SERVO_IZQUIERDA = 130;
const int SERVO_DERECHA   = 50;

const float Ts        = 0.05f;
const float V_MAX     = 0.40f;
const float V_MIN     = 0.18f;
const float DELTA_MAX = 0.40f;
const int   P         = 20;

const float W_X = 20.0f;
const float W_Y = 20.0f;
const float W_T =  2.0f;

const float LR_V = 0.006f;
const float SLEW_DELTA = 0.08f;

const float K_STANLEY = 0.3f;
const int   LOOKAHEAD_STANLEY = 25;   // 🔧 reducido

const int   N_TRAJ = 3770;
const float ESCALA = 0.07f;

float traj_x[N_TRAJ], traj_y[N_TRAJ], traj_theta[N_TRAJ];

struct State   { float x, y, theta; };
struct Control { float v, delta; };

State   robot  = {0.0f, 0.0f, 0.0f};
Control U_seq[P];
Control u_prev = {0.0f, 0.0f};

volatile long pulsosIzq = 0, pulsosDer = 0;
long lastP_Izq = 0, lastP_Der = 0;
float gyroZ_offset = 0.0f;
int   traj_idx = 0;
int   ciclosParado = 0;
bool  robotParado = false;

Servo miServo;

void IRAM_ATTR countIzq() {
    (digitalRead(ENC_IZQ_DT) == LOW) ? pulsosIzq++ : pulsosIzq--;
}
void IRAM_ATTR countDer() {
    (digitalRead(ENC_DER_DT) == LOW) ? pulsosDer++ : pulsosDer--;
}

float normAng(float a) {
    while (a >  M_PI) a -= 2.0f * M_PI;
    while (a < -M_PI) a += 2.0f * M_PI;
    return a;
}

int idxCircular(int i) {
    return ((i % N_TRAJ) + N_TRAJ) % N_TRAJ;
}

//BUSCA ADELANTE Y ATRÁS

int avanzarIndice(int idx_actual, int ventana) {
    float minCosto = 1e9f;
    int bestIdx = idx_actual;

    for (int di = -ventana/2; di < ventana; di++) {
        int i = idxCircular(idx_actual + di);

        float dx = robot.x - traj_x[i];
        float dy = robot.y - traj_y[i];
        float distSq = dx*dx + dy*dy;

        float penIdx = (float)(di * di) * 0.00002f;

        if (distSq + penIdx < minCosto) {
            minCosto = distSq + penIdx;
            bestIdx = i;
        }
    }
    return bestIdx;
}

float stanleyDelta(float v_actual) {
    int ref_idx = idxCircular(traj_idx + LOOKAHEAD_STANLEY);

    float theta_ref = traj_theta[ref_idx];
    float heading_err = normAng(theta_ref - robot.theta);

    float dx = robot.x - traj_x[ref_idx];
    float dy = robot.y - traj_y[ref_idx];

    // 🔧 SIGNO CORREGIDO
    float cross_err = dy * cosf(theta_ref) - dx * sinf(theta_ref);

    float v_safe = max(v_actual, 0.10f);

    float delta = heading_err + atanf(K_STANLEY * cross_err / v_safe);

    return constrain(delta, -DELTA_MAX, DELTA_MAX);
}

void aplicarMotor(float vel, int pinPWM, int p1, int p2) {
    if (fabsf(vel) < 0.01f) {
        digitalWrite(p1, LOW);
        digitalWrite(p2, LOW);
        analogWrite(pinPWM, 0);
        return;
    }
    int pwmVal = constrain((int)(fabsf(vel) * 255.0f / V_MAX), 110, 255);
    if (ciclosParado > 0) {
        pwmVal = 200;
        ciclosParado--;
    }
    digitalWrite(p1, vel >= 0.0f ? LOW  : HIGH);
    digitalWrite(p2, vel >= 0.0f ? HIGH : LOW);
    analogWrite(pinPWM, pwmVal);
}

void ejecutarAccion(float v, float delta) {
    delta = constrain(delta,
                      u_prev.delta - SLEW_DELTA,
                      u_prev.delta + SLEW_DELTA);
    delta = constrain(delta, -DELTA_MAX, DELTA_MAX);

    float v_base = v * (1.0f - (fabsf(delta) / DELTA_MAX) * 0.40f);
    v_base = constrain(v_base, 0.0f, V_MAX);

    float ratio = 0.7f * (ANCHO_VIA / (2.0f * L)) * tanf(delta);
    float vDer  = v_base * (1.0f + ratio);
    float vIzq  = v_base * (1.0f - ratio);

    aplicarMotor(vDer, ENA, IN1, IN2);
    aplicarMotor(vIzq, ENB, IN3, IN4);

    float norm   = delta / DELTA_MAX;
    float grados = SERVO_CENTRO + norm * (SERVO_IZQUIERDA - SERVO_CENTRO);
    miServo.write((int)constrain(grados, (float)SERVO_DERECHA, (float)SERVO_IZQUIERDA));

    u_prev = {v_base, delta};
}

float calcularCostoV(State s0, Control* U, int idx) {
    float J = 0.0f;
    State s  = s0;

    for (int k = 0; k < P; k++) {
        s.x    += Ts * U[k].v * cosf(s.theta);
        s.y    += Ts * U[k].v * sinf(s.theta);
        s.theta = normAng(s.theta + Ts * (U[k].v / L) * tanf(U[k].delta));

        int ref = idxCircular(idx + k);
        float dX = s.x - traj_x[ref];
        float dY = s.y - traj_y[ref];
        float dT = normAng(s.theta - traj_theta[ref]);

        J += W_X * dX*dX + W_Y * dY*dY + W_T * dT*dT;
    }
    return J;
}

void actualizarOdometria(float dt) {
    long dPIzq = pulsosIzq - lastP_Izq;
    long dPDer = pulsosDer - lastP_Der;
    lastP_Izq  = pulsosIzq;
    lastP_Der  = pulsosDer;

    float dI = (dPIzq / PPR) * 2.0f * M_PI * WHEEL_RADIUS;
    float dD = (dPDer / PPR) * 2.0f * M_PI * WHEEL_RADIUS;
    float dC = (dI + dD) / 2.0f;

    Wire.beginTransmission(0x68);
    Wire.write(0x47);
    Wire.endTransmission(false);
    Wire.requestFrom(0x68, 2, true);
    int16_t rawG = (Wire.read() << 8) | Wire.read();
    float gZ = (rawG - gyroZ_offset) * (250.0f / 32768.0f) * (M_PI / 180.0f);

    float dThetaEnc = (dD - dI) / ANCHO_VIA;
    float giroAporte = 0.0f;
    if (fabsf(dC) > 0.0001f) {
        giroAporte = 0.10f * gZ * dt;
    }

    robot.theta = normAng(robot.theta + 0.90f * dThetaEnc + giroAporte);
    robot.x    += dC * cosf(robot.theta);
    robot.y    += dC * sinf(robot.theta);
}

void setup() {
    Serial.begin(115200);
    Wire.begin(21, 22);

    for (int i = 0; i < N_TRAJ; i++) {
        float th = i * 0.01f;
        float r  = expf(sinf(th))
                 - 2.0f * cosf(4.0f * th)
                 + powf(sinf((2.0f * th - M_PI) / 24.0f), 5.0f);
        traj_x[i] = r * cosf(th) * ESCALA;
        traj_y[i] = r * sinf(th) * ESCALA;
    }

    for (int i = 0; i < N_TRAJ - 1; i++) {
        traj_theta[i] = atan2f(traj_y[i+1] - traj_y[i],
                               traj_x[i+1] - traj_x[i]);
    }
    traj_theta[N_TRAJ-1] = traj_theta[N_TRAJ-2];

    float minD = 1e9f;
    for (int i = 0; i < N_TRAJ; i++) {
        float d = traj_x[i]*traj_x[i] + traj_y[i]*traj_y[i];
        if (d < minD) { minD = d; traj_idx = i; }
    }

    float ox = traj_x[traj_idx], oy = traj_y[traj_idx];
    for (int i = 0; i < N_TRAJ; i++) {
        traj_x[i] -= ox;
        traj_y[i] -= oy;
    }

    pinMode(IN1, OUTPUT); pinMode(IN2, OUTPUT); pinMode(ENA, OUTPUT);
    pinMode(IN3, OUTPUT); pinMode(IN4, OUTPUT); pinMode(ENB, OUTPUT);

    pinMode(ENC_IZQ_CLK, INPUT_PULLUP);
    attachInterrupt(digitalPinToInterrupt(ENC_IZQ_CLK), countIzq, RISING);
    pinMode(ENC_DER_CLK, INPUT_PULLUP);
    attachInterrupt(digitalPinToInterrupt(ENC_DER_CLK), countDer, RISING);

    miServo.attach(PIN_SERVO);
    miServo.write(SERVO_CENTRO);

    Wire.beginTransmission(0x68); Wire.write(0x6B); Wire.write(0x00); Wire.endTransmission(true);
    Wire.beginTransmission(0x68); Wire.write(0x1B); Wire.write(0x00); Wire.endTransmission(true);

    delay(2000);

    long suma = 0;
    for (int i = 0; i < 200; i++) {
        Wire.beginTransmission(0x68); Wire.write(0x47); Wire.endTransmission(false);
        Wire.requestFrom(0x68, 2, true);
        suma += (int16_t)(Wire.read() << 8 | Wire.read());
        delay(5);
    }
    gyroZ_offset = suma / 200.0f;

    for (int i = 0; i < P; i++) U_seq[i] = {V_MIN, 0.0f};
}

void loop() {
    unsigned long tStart = millis();

    actualizarOdometria(Ts);

    traj_idx = avanzarIndice(traj_idx, 60);

    float delta_stanley = stanleyDelta(u_prev.v);

    for (int i = 0; i < P; i++) U_seq[i].delta = delta_stanley;

    float eps = 0.02f;
    float v_t = U_seq[0].v;
    U_seq[0].v = v_t + eps;
    float Jvp = calcularCostoV(robot, U_seq, traj_idx);
    U_seq[0].v = v_t - eps;
    float Jvm = calcularCostoV(robot, U_seq, traj_idx);
    U_seq[0].v = v_t;

    float gV = (Jvp - Jvm) / (2.0f * eps);
    U_seq[0].v = constrain(v_t - LR_V * gV, V_MIN, V_MAX);

    ejecutarAccion(U_seq[0].v, delta_stanley);

    for (int i = 0; i < P - 1; i++) U_seq[i] = U_seq[i+1];

    long elapsed = millis() - tStart;
    if (elapsed < 50) delay(50 - elapsed);
}