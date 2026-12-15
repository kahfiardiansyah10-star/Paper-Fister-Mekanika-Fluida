/*
 * siphon_hcsr04_logger.ino
 * Proyek Fisika Terapan - Mekanika Fluida
 * Topik: Karakterisasi Aliran Siphon Menggunakan Sensor HC-SR04 dan Validasi Model Bernoulli
 *
 * Fungsi Arduino (sesuai pembagian perangkat):
 *   Membaca jarak permukaan air dari sensor ultrasonik HC-SR04 dengan kompensasi suhu,
 *   melakukan prosedur koreksi nol (kalibrasi tinggi pemasangan H_pasang),
 *   dan mengirim data berformat CSV ke Serial Monitor untuk diolah oleh Python.
 *
 * Pengkabelan (Arduino Uno / Nano):
 *   HC-SR04 VCC  -> 5V
 *   HC-SR04 GND  -> GND
 *   HC-SR04 TRIG -> Pin Digital 9
 *   HC-SR04 ECHO -> Pin Digital 10
 *   (Opsional) Tombol START/STOP -> Pin Digital 2 (INPUT_PULLUP ke GND)
 */

#include <Arduino.h>

// --- Konfigurasi Pin & Parameter Fisik ---
const int TRIG_PIN = 9;
const int ECHO_PIN = 10;

// Suhu ruang/udara terukur (derajat Celcius) untuk kompensasi kecepatan bunyi
// Ubah sesuai hasil pembacaan termometer saat praktikum
const float SUHU_UDARA_C = 27.0;

// Tinggi pemasangan permukaan transduser HC-SR04 di atas dasar tangki (mm)
// Diukur dengan mistar baja saat set-up awal, atau dikalibrasi saat tangki kosong
float H_pasang_mm = 450.0;

// Interval pencuplikan (ms) -> 2000 ms (2 detik) sesuai Praktikum Pengosongan Tangki
const unsigned long INTERVAL_MS = 2000;

// Jumlah pengulangan ping per titik waktu untuk meredam derau acak
const int JUMLAH_PING = 10;

unsigned long waktuMulaiMs = 0;
unsigned long waktuTerakhirMs = 0;
bool headerTercetak = false;

// Menghitung kecepatan bunyi di udara kering (m/s) terhadap suhu T (C)
float kecepatanBunyi_m_s(float suhuC) {
  return 331.3 + 0.606 * suhuC;
}

// Membaca satu kali jarak dalam cm; mengembalikan -1.0 jika timeout
float bacaJarakSekaliCm(float vBunyi_m_s) {
  digitalWrite(TRIG_PIN, LOW);
  delayMicroseconds(3);
  digitalWrite(TRIG_PIN, HIGH);
  delayMicroseconds(10);
  digitalWrite(TRIG_PIN, LOW);

  // Timeout 30.000 us (~5 m pulang-pergi) agar tidak macet bila pantulan hilang
  unsigned long durasiUs = pulseIn(ECHO_PIN, HIGH, 30000UL);
  if (durasiUs == 0) {
    return -1.0;
  }

  // d (cm) = (v (m/s) * 100 (cm/m) * t (us) * 1e-6 (s/us)) / 2
  float jarakCm = (vBunyi_m_s * 100.0 * (float)durasiUs * 1.0e-6) / 2.0;
  return jarakCm;
}

// Mengambil median dari N pembacaan valid untuk menolak pencilan pantulan
float bacaJarakStabilCm(int nSampel, float vBunyi_m_s) {
  float sampel[25];
  int valid = 0;
  int batas = min(nSampel, 25);

  for (int i = 0; i < batas; i++) {
    float d = bacaJarakSekaliCm(vBunyi_m_s);
    if (d >= 2.0 && d <= 200.0) { // Rentang sahih HC-SR04 (hindari dead-zone < 2 cm)
      sampel[valid++] = d;
    }
    delay(35); // Jeda antar ping >= 30 ms agar gema sebelumnya habis
  }

  if (valid == 0) {
    return -1.0;
  }

  // Insertion sort sederhana untuk mencari median
  for (int i = 1; i < valid; i++) {
    float key = sampel[i];
    int j = i - 1;
    while (j >= 0 && sampel[j] > key) {
      sampel[j + 1] = sampel[j];
      j--;
    }
    sampel[j + 1] = key;
  }

  if (valid % 2 == 1) {
    return sampel[valid / 2];
  } else {
    return 0.5 * (sampel[valid / 2 - 1] + sampel[valid / 2]);
  }
}

void setup() {
  pinMode(TRIG_PIN, OUTPUT);
  pinMode(ECHO_PIN, INPUT);
  Serial.begin(115200);
  while (!Serial) {
    ; // Tunggu koneksi serial siap
  }

  float vBunyi = kecepatanBunyi_m_s(SUHU_UDARA_C);

  Serial.println("# ====================================================");
  Serial.println("# Siphon HC-SR04 Data Logger - Fisika Terapan (Fluida)");
  Serial.println("# Letakkan sensor di atas tangki, pastikan tangki siap.");
  Serial.print("# Kecepatan bunyi terkompensasi: ");
  Serial.print(vBunyi, 2);
  Serial.println(" m/s");
  Serial.print("# H_pasang acuan (mm): ");
  Serial.println(H_pasang_mm, 1);
  Serial.println("# Perekaman dimulai dalam 3 detik...");
  Serial.println("# ====================================================");
  delay(3000);

  waktuMulaiMs = millis();
  waktuTerakhirMs = waktuMulaiMs - INTERVAL_MS;
}

void loop() {
  unsigned long sekarang = millis();
  if (sekarang - waktuTerakhirMs >= INTERVAL_MS) {
    waktuTerakhirMs = sekarang;

    if (!headerTercetak) {
      Serial.println("waktu_s,jarak_cm,h_mm,suhu_C");
      headerTercetak = true;
    }

    float vBunyi = kecepatanBunyi_m_s(SUHU_UDARA_C);
    float jarakCm = bacaJarakStabilCm(JUMLAH_PING, vBunyi);

    if (jarakCm > 0.0) {
      float waktuS = (sekarang - waktuMulaiMs) / 1000.0;
      float hMm = H_pasang_mm - (jarakCm * 10.0);
      if (hMm < 0.0) hMm = 0.0;

      Serial.print(waktuS, 2);
      Serial.print(",");
      Serial.print(jarakCm, 2);
      Serial.print(",");
      Serial.print(hMm, 2);
      Serial.print(",");
      Serial.println(SUHU_UDARA_C, 1);
    } else {
      Serial.println("# Peringatan: pembacaan HC-SR04 di luar rentang / timeout");
    }
  }
}
