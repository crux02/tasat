#include <Arduino.h>
#include <ESP32Servo.h>
#include <Wire.h>
#include <math.h>

const int PIN_SERVO      = 15;
const int IN1 = 14, IN2 = 27, ENA = 13;   // Motor Derecho
const int IN3 = 26, IN4 = 25, ENB = 12;   // Motor Izquierdo
const int ENC_IZQ_CLK   = 32, ENC_IZQ_DT = 34;
const int ENC_DER_CLK   = 33, ENC_DER_DT = 35;


//parametros fisicos

const float L            = 0.185f;     // Distancia entre ejes [m]
const float ANCHO_VIA    = 0.16f;     // Ancho entre ruedas [m]
//   ↑ Si las orejas izq/der son asimétricas, prueba 0.16 o 0.18
const float WHEEL_RADIUS = 0.0335f;    // Radio rueda [m]
const float PPR          = 1800.0f;   // KY-040 (20 ppr) × reductora 1:90

//parametros del servo

const int SERVO_CENTRO    = 90;
const int SERVO_IZQUIERDA = 130;   // delta > 0
const int SERVO_DERECHA   = 50;    // delta < 0


//mpc

const float Ts        = 0.05f;    // Tiempo de muestreo [s]
const float V_MAX     = 0.45f;    // Velocidad máxima [m/s]
const float V_MIN     = 0.08f;    // Velocidad mínima — evita paradas [m/s]
const float DELTA_MAX = 0.40f;    // Ángulo máximo dirección [rad] ~23°
const int   P         = 20;       // Horizonte de predicción

// Pesos función de costo
const float W_X = 20.0f;
const float W_Y = 20.0f;
const float W_T =  2.0f;

//Tasas de aprendizaje gradiente
const float LR_V      = 0.008f;
const float LR_D      = 0.010f;

// Slew rate dirección [rad/ciclo]
const float SLEW_DELTA = 0.06f;

const int   N_TRAJ = 3770;
const float ESCALA = 0.30f;   // <-- REDUCE AQUÍ para que quepa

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

// Índice circular — la mariposa es una curva cerrada, loop infinito
int idxCircular(int i) {
    return ((i % N_TRAJ) + N_TRAJ) % N_TRAJ;
}


//busqueda del punto mas cercano

int buscarPuntoMasCercano(int idx_actual, int ventana) {
    float minD    = 1e9f;
    int   bestIdx = idx_actual;

    // Busca desde un poco antes hasta ventana adelante
    for (int di = -3; di < ventana; di++) {
        int i = idxCircular(idx_actual + di);
        float dx = robot.x - traj_x[i];
        float dy = robot.y - traj_y[i];
        float d  = dx*dx + dy*dy;
        if (d < minD) {
            minD    = d;
            bestIdx = i;
        }
    }
    return bestIdx;
}

//ACTUADORES

void aplicarMotor(float vel, int pinPWM, int p1, int p2) {
    if (fabsf(vel) < 0.01f) {
        digitalWrite(p1, LOW);
        digitalWrite(p2, LOW);
        analogWrite(pinPWM, 0);
        return;
    }
    int pwmVal = constrain((int)(fabsf(vel) * 255.0f / V_MAX), 100, 255);
    digitalWrite(p1, vel >= 0.0f ? LOW  : HIGH);
    digitalWrite(p2, vel >= 0.0f ? HIGH : LOW);
    analogWrite(pinPWM, pwmVal);
}

void ejecutarAccion(float v, float delta) {
    // Slew rate
    delta = constrain(delta,
                      u_prev.delta - SLEW_DELTA,
                      u_prev.delta + SLEW_DELTA);
    delta = constrain(delta, -DELTA_MAX, DELTA_MAX);

    // Reducción de velocidad en curva
    float v_base = v * (1.0f - (fabsf(delta) / DELTA_MAX) * 0.35f);
    v_base = constrain(v_base, 0.0f, V_MAX);

    // Torque vectoring — diferencial cinemático de Ackermann
    float ratio = 0.7f * (ANCHO_VIA / (2.0f * L)) * tanf(delta);
    float vDer  = v_base * (1.0f + ratio);
    float vIzq  = v_base * (1.0f - ratio);

    aplicarMotor(vDer, ENA, IN1, IN2);
    aplicarMotor(vIzq, ENB, IN3, IN4);

    // Servo: mapeo float continuo
    float norm   = delta / DELTA_MAX;
    float grados = SERVO_CENTRO + norm * (SERVO_IZQUIERDA - SERVO_CENTRO);
    miServo.write((int)constrain(grados, (float)SERVO_DERECHA, (float)SERVO_IZQUIERDA));

    u_prev = {v_base, delta};
}


// funcion de costos indice circulares

float calcularCosto(State s0, Control* U, int idx) {
    float J = 0.0f;
    State s  = s0;

    for (int k = 0; k < P; k++) {
        s.x    += Ts * U[k].v * cosf(s.theta);
        s.y    += Ts * U[k].v * sinf(s.theta);
        s.theta = normAng(s.theta + Ts * (U[k].v / L) * tanf(U[k].delta));

        int ref = idxCircular(idx + k);   // wrap-around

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

    // Leer giroscopio Z — MPU6050 registro 0x47
    Wire.beginTransmission(0x68);
    Wire.write(0x47);
    Wire.endTransmission(false);
    Wire.requestFrom(0x68, 2, true);
    int16_t rawG = (Wire.read() << 8) | Wire.read();
    float gZ = (rawG - gyroZ_offset) * (250.0f / 32768.0f) * (M_PI / 180.0f);

    // Fusión: 85% encoder, 15% giroscopio
    float dThetaEnc = (dD - dI) / ANCHO_VIA;
    robot.theta = normAng(robot.theta + 0.85f * dThetaEnc + 0.15f * gZ * dt);
    robot.x    += dC * cosf(robot.theta);
    robot.y    += dC * sinf(robot.theta);
}


void setup() {
    Serial.begin(115200);
    Wire.begin(21, 22);

    // --- Generar trayectoria Mariposa de Fay ---
    for (int i = 0; i < N_TRAJ; i++) {
        float th = i * 0.01f;
        float r  = expf(sinf(th))
                 - 2.0f * cosf(4.0f * th)
                 + powf(sinf((2.0f * th - M_PI) / 24.0f), 5.0f);
        traj_x[i] = r * cosf(th) * ESCALA;
        traj_y[i] = r * sinf(th) * ESCALA;
    }

    // Ángulos de referencia
    for (int i = 0; i < N_TRAJ - 1; i++) {
        traj_theta[i] = atan2f(traj_y[i+1] - traj_y[i],
                               traj_x[i+1] - traj_x[i]);
    }
    traj_theta[N_TRAJ-1] = traj_theta[N_TRAJ-2];

    // Encontrar punto más cercano al origen y trasladar ahí
    float minD = 1e9f;
    for (int i = 0; i < N_TRAJ; i++) {
        float d = traj_x[i]*traj_x[i] + traj_y[i]*traj_y[i];
        if (d < minD) { minD = d; traj_idx = i; }
    }
    float ox = traj_x[traj_idx];
    float oy = traj_y[traj_idx];
    for (int i = 0; i < N_TRAJ; i++) {
        traj_x[i] -= ox;
        traj_y[i] -= oy;
    }

    //Imprimir dimensiones de la figura para verificar que cabe
    float xMin=1e9, xMax=-1e9, yMin=1e9, yMax=-1e9;
    for (int i = 0; i < N_TRAJ; i++) {
        if (traj_x[i] < xMin) xMin = traj_x[i];
        if (traj_x[i] > xMax) xMax = traj_x[i];
        if (traj_y[i] < yMin) yMin = traj_y[i];
        if (traj_y[i] > yMax) yMax = traj_y[i];
    }
    Serial.printf("=== Trayectoria generada ===\n");
    Serial.printf("  Ancho X: %.2fm (%.0f a %.0f cm)\n", xMax-xMin, xMin*100, xMax*100);
    Serial.printf("  Alto  Y: %.2fm (%.0f a %.0f cm)\n", yMax-yMin, yMin*100, yMax*100);
    Serial.printf("  Inicio:  idx=%d  x=%.3f  y=%.3f\n", traj_idx, traj_x[traj_idx], traj_y[traj_idx]);

    //Pines motores
    pinMode(IN1, OUTPUT); pinMode(IN2, OUTPUT); pinMode(ENA, OUTPUT);
    pinMode(IN3, OUTPUT); pinMode(IN4, OUTPUT); pinMode(ENB, OUTPUT);

    // Encoders
    pinMode(ENC_IZQ_CLK, INPUT_PULLUP);
    attachInterrupt(digitalPinToInterrupt(ENC_IZQ_CLK), countIzq, RISING);
    pinMode(ENC_DER_CLK, INPUT_PULLUP);
    attachInterrupt(digitalPinToInterrupt(ENC_DER_CLK), countDer, RISING);

    // servo
    miServo.attach(PIN_SERVO);
    miServo.write(SERVO_CENTRO);

    //MPU6050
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
    Serial.printf("  Gyro offset: %.2f\n", gyroZ_offset);

    for (int i = 0; i < P; i++) U_seq[i] = {0.15f, 0.0f};
}

// loop

void loop() {
    unsigned long tStart = millis();

    // Odometría
    actualizarOdometria(Ts);

    //Busca punto de referencia más cercano
    traj_idx = buscarPuntoMasCercano(traj_idx, 40);

    //mpc
    float J0  = calcularCosto(robot, U_seq, traj_idx);
    float eps = 0.01f;

    // Gradiente en v
    float v_t = U_seq[0].v;
    U_seq[0].v += eps;
    float gV = (calcularCosto(robot, U_seq, traj_idx) - J0) / eps;
    U_seq[0].v = constrain(v_t - LR_V * gV, V_MIN, V_MAX);

    // Gradiente en delta
    float d_t = U_seq[0].delta;
    U_seq[0].delta += eps;
    float gD = (calcularCosto(robot, U_seq, traj_idx) - J0) / eps;
    U_seq[0].delta = constrain(d_t - LR_D * gD, -DELTA_MAX, DELTA_MAX);

    // Ejecutar
    ejecutarAccion(U_seq[0].v, U_seq[0].delta);

    // Shift warm-start
    for (int i = 0; i < P - 1; i++) U_seq[i] = U_seq[i+1];

    // Avanzar índice (circular)
    traj_idx = idxCircular(traj_idx + 1);


    Serial.printf("idx=%4d | pos=(%.3f,%.3f) th=%.2f | ref=(%.3f,%.3f) | v=%.2f d=%.3f\n",
                  traj_idx,
                  robot.x, robot.y, robot.theta,
                  traj_x[traj_idx], traj_y[traj_idx],
                  U_seq[0].v, U_seq[0].delta);

    // Sincronización temporal exacta
    long elapsed = (long)(millis() - tStart);
    if (elapsed < 50) delay(50 - elapsed);
}
