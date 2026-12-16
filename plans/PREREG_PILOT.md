# PREREG_PILOT: pilot cho IDEA_A (giám sát vườn có bảo đảm báo động sai)

Viết ngày 15/12/2026, bắt đầu 23:22 +07. Chốt bằng sha256 trong `PREREG_PILOT.sha256`. Mọi thay đổi sau khi chốt ghi
vào `../DEVIATIONS.md`.

## 0. Những gì đã thấy trước khi viết (không phải kết quả xác nhận)

- **Mô tả dữ liệu, không có kết quả báo động:**
  - mỗi vườn mỗi năm có 22–37 ngày quang (trung vị 31–33);
  - mùa mưa (tháng 6–10) gần như không có ảnh;
  - cỡ vườn trung vị 48 pixel.
- **Mô phỏng (`src/selftest.py`, scratchpad `cap_check*.py`), dùng để chọn luật K4:**
  - K0 đúng mức α;
  - K2 (Bonferroni theo tháng) báo động sai 0–1,5% ở α = 0,10, tức rất bảo thủ;
  - CuSum và MoSum của `nrt` báo động sai 61–64% trên nhiễu trắng ở cấu hình mặc định, do thành phần xu hướng ngoại
    suy từ lịch sử 1 năm. Với `trend=False` thì còn 6–9%;
  - trần ngân sách theo lịch tuyến tính với ứng viên z ≥ 6 cho tỷ lệ báo động sai 2–5% và độ nhạy 0,76–0,94.
- Chưa chạy bất kỳ bộ giám sát nào trên chuỗi NDVI thật.

## 1. Dữ liệu

- `results/series.npz` (sha256 aaad8200…d3d6), dựng bằng `src/build_series.py` (sha256 4d751fcd…1ec9).
- 1075 polygon ViCoffee-S2, 226 ngày từ 2023 đến 2025.
- Chuỗi NDVI là trung vị trên pixel tâm-trong-polygon có SCL 4 hoặc 5. Một ngày tính là quan sát được nếu ≥ 50% pixel
  của vườn quang.
- Site = pid (10 site). Một vườn hợp lệ trong một mùa nếu có ≥ 5 quan sát ở năm lịch sử.

## 2. Mùa

- S24: lịch sử 2023, giám sát 2024.
- S25: lịch sử 2024, giám sát 2025.

## 3. Tập đánh giá

| Tập | Định nghĩa |
|---|---|
| V (ổn định đã kiểm) | `review == stable_coffee` (185 vườn), dùng cho cả hai mùa |
| E24 (biến động chính, S24) | `lost_from_2024` hoặc `temporary_2024` (18) |
| E25 (biến động chính, S25) | `lost_from_2025` (6) |
| E24b (phụ, S24) | `replanted_2023_2024` (20) |

Mọi vườn khác vẫn nằm trong tập tham chiếu không nhãn của site, nhưng không tính vào chỉ số.

**Trọng số thiết kế cho V:**
- tầng "screened" (177 polygon, kiểm toàn bộ) có trọng số 1;
- tầng "control" (100 vườn rút ngẫu nhiên từ 898 polygon không bị screen năm nào) có trọng số 898/100 = 8,98.

## 4. Bộ giám sát

**Điểm số của IDEA_A:** `drop_cusum` trong `src/monitors.py`, κ = 0,5, sàn σ 0,01, bỏ thành phần chung bằng trung vị
cùng ngày của site (cần ≥ 5 vườn quan sát được). M là cực đại chạy, g ≡ 1.

| Mã | Luật | Loại |
|---|---|---|
| K0 | Cuối mùa: p conformal của M cuối mùa so với mọi vườn hợp lệ cùng site; báo động khi p ≤ α | chính xác, không trực tuyến |
| **K4 (chính)** | Trần ngân sách `capped`: ứng viên khi z vững của M (so với trung vị và MAD của các vườn hợp lệ cùng site cùng ngày, sàn MAD 0,5) ≥ 6; lịch tuyến tính; B = ⌊α·n_site⌋ | chính xác, trực tuyến |
| K4b | Như K4 nhưng ứng viên khi M ≥ 5 | chính xác, trực tuyến |
| K1 | Chỉ cho S25: ngưỡng = thống kê thứ tự ⌈(1−α)(n+1)⌉ của M cuối mùa S24 của mọi vườn hợp lệ cùng site | gần đúng, trực tuyến |
| K2 | Bonferroni theo tháng, α/12 | tham khảo |

α ∈ {0,05; 0,10}; **α chính là 0,10**.

**Baseline `nrt` 0.3.0** (`trend=False`, bậc điều hòa và phương pháp fit theo mặc định của từng lớp):
- CuSum, danh định 0,05;
- MoSum, danh định 0,05;
- EWMA, sensitivity 2;
- CCDC, sensitivity 3, `screen_outliers=None` vì chỉ có NDVI;
- IQR, 1,5.

Một vườn bị báo động nếu |process| ≥ boundary ở bất kỳ ngày nào trong mùa (hai phía, như `nrt` cài đặt). Vườn không fit
được (mask ≠ 1) không bị báo động và được ghi số lượng.

**Quy tắc NDVI mùa khô** (dạng giám sát của QA ViCoffee): báo động nếu NDVI mùa khô (trung vị tháng 1–4) < 0,40, hoặc
nếu dị thường so với trung vị toàn vùng giảm > 0,15 so với năm trước.

## 5. Chỉ số

- **Tỷ lệ báo động sai có trọng số** trên V: Σ wᵢaᵢ / Σ wᵢ. CI 95% bằng bootstrap phân tầng (5000 lần, seed 0,
  percentile). Kèm tỷ lệ không trọng số theo từng tầng, có CI Wilson.
- **π̂ của từng mùa:** tỷ lệ có trọng số của các vườn đã kiểm có quyết định mà không phải `stable_coffee`. Cận
  [(α−π̂)/(1−π̂), α/(1−π̂)].
- **Độ nhạy (recall)** trên E24 ∪ E25 (24 vườn, gộp hai mùa), có CI Wilson.
- Ngày phát hiện trung vị của các biến động bắt được.

## 6. Tiêu chí (đặt trước)

- **P1 (vấn đề có thật).** CuSum hoặc MoSum (danh định 0,05) có cận dưới CI 95% của tỷ lệ báo động sai có trọng số
  > 0,10 (gấp đôi danh định) ở ít nhất một mùa.
- **P2 (hợp lệ).** Với K0 và K4 ở α = 0,10, ở cả hai mùa, cận dưới CI 95% của tỷ lệ báo động sai có trọng số
  ≤ α/(1−π̂).
- **P3 (có ích).** Hai điều kiện:
  1. độ nhạy gộp của K4 ở α = 0,10 ≥ 0,50;
  2. độ nhạy đó ≥ (độ nhạy của baseline tốt nhất trong số các baseline có tỷ lệ báo động sai có trọng số ≤ 0,10 ở cả
     hai mùa) − 0,15.

  Nếu không có baseline nào đạt điều kiện đó thì so với baseline "oracle": điểm số của baseline là max |process|/
  boundary, ngưỡng chỉnh theo từng mùa sao cho tỷ lệ báo động sai có trọng số trên V bằng của K4.

**Quyết định:**
- Đạt cả P1, P2, P3: viết PREREGISTRATION v1 cho nghiên cứu chính.
- Trượt P1: báo người dùng. Đóng góp khi đó chỉ còn bảo đảm và thiết kế ngân sách, nên yếu hơn.
- Trượt P2: kiểm tính hoán đổi (Mondrian theo cỡ vườn), làm ở vòng 2 và ghi là exploratory.
- Trượt P3: đổi điểm số (NDMI, pixel trong), làm ở vòng 2 và ghi là exploratory.

## 7. Exploratory (khai báo trước)

- Điểm số NDMI.
- Chuỗi pixel trong.
- K4b.
- Báo động chỉ một phía (giảm) của baseline.
- Baseline ở cấu hình mặc định có xu hướng (`trend=True`).
- Tỷ lệ báo động sai theo site và theo cỡ vườn.
- E24b.
- Thí nghiệm cấy quỹ đạo mất vườn thật vào vườn ổn định (độ trễ phát hiện).

## 8. Máy

CPU trên kylan: `OMP_NUM_THREADS=4 nice -n 10 taskset -c 20-27`. Kết quả ghi vào `results/pilot.json`.
