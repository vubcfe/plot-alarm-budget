# PREREGISTRATION v1: nghiên cứu chính của IDEA_A

Viết ngày 15/12/2026, sau pilot (`ideation/PREREG_PILOT.md`, `results/pilot.json`; pilot đạt P1, P2, P3). Chốt bằng
sha256 và giờ trong `PREREGISTRATION.sha256`. Mọi thay đổi sau khi chốt ghi vào `DEVIATIONS.md`.

**Đã biết lúc viết:**
- Toàn bộ kết quả pilot trên cà phê.
- Metadata Bồ Đào Nha: 197 ô, 30.981 thửa, 308 thửa đổi cây, 63–71 ngày mỗi ô. Đã chạy thử đọc ảnh 24 job (một ô)
  để kiểm hình học: số pixel bằng 0,996 lần diện tích dự kiến, NDVI trung vị khoảng 0,3.
- Bộ tải ảnh đang chạy, nhưng chưa dựng chuỗi theo thửa và chưa tính bất kỳ chỉ số nào trên dữ liệu Bồ Đào Nha.
- Chưa chạy phần cấy tín hiệu, baseline chuẩn hóa hay danh sách BH trên bất kỳ dữ liệu nào.

## 1. Dữ liệu

**Cà phê (ViCoffee-S2):** như PREREG_PILOT mục 1–3. Hai mùa S24, S25; tập V có trọng số; E24, E25.

**Ô liu Bồ Đào Nha (PT):**
- Tập gốc: `candidates.parquet` của `journals/vlm_alert_triage_26_16/ext_lpis`, dựng ngày 02/11/2026 từ khai báo
  LPIS (IFAP, fiboa) các năm 2021, 2022, 2023, 2025. Gồm thửa khai báo ô liu năm 2022, diện tích ≥ 0,2 ha.
  - **kept**: ô liu cả bốn năm;
  - **changed**: ô liu năm 2021 và 2022, cây khác (không phải loại hành chính) năm 2023 và 2025;
  - mọi liên kết giữa các năm cần IoU ≥ 0,8.
- Site: ô 5,12 km trong EPSG:3763, có ≥ 1 thửa changed và ≥ 30 thửa (`src/pt_prepare.py`). Kết quả: 197 ô,
  30.673 thửa kept, 308 thửa changed.
- Ảnh: Sentinel-2 L2A từ Planetary Computer, một tile MGRS cho mỗi ô. Mỗi nửa tháng của 2021–2023 lấy một ngày có
  mây thấp nhất (cloud < 70%, nodata < 50%), chọn chỉ theo metadata.
- NDVI: trung vị trên pixel tâm-trong-polygon có SCL 4 hoặc 5. Lấy DN − 1000 khi baseline ≥ 04.00. Một ngày tính
  là quan sát được nếu ≥ 50% pixel của thửa quang (`src/pt_fetch.py`).
- Mùa: lịch sử 2021, giám sát 2022–2023 (một mùa 24 tháng, vì việc đổi cây nằm giữa khai báo xuân 2022 và
  xuân 2023).
- V_PT = kept, E_PT = changed. Thửa hợp lệ nếu có ≥ 5 quan sát trong năm lịch sử.
- π̂_PT = số changed / số thửa hợp lệ trong các ô đã chọn.
- **Giới hạn khai báo:** khai báo có thể trễ hoặc chỉ mang tính hành chính.
  - Một số thửa kept có thể đã thật sự đổi, nên FA ước lượng trên V_PT là cận trên của FA thật.
  - Một số thửa changed có thể không đổi gì nhìn thấy được, nên độ nhạy ước lượng là cận dưới.

## 2. Phương pháp

Mã, tham số và điểm số giống hệt pilot (`src/monitors.py`; sai lệch D1, D2). PT dùng ngày thật của từng ô; `nrt` chạy
riêng cho từng ô.

| Mã | Mô tả |
|---|---|
| **K4 @0,10 (chính)**, K4 @0,05 | trần ngân sách, z vững ≥ 6, lịch tuyến tính |
| K0 | p conformal cuối mùa |
| K4b, K2 | phụ. Checkpoint của K2 là ngày giám sát cuối cùng mỗi tháng |
| Baseline `nrt` | CuSum, MoSum, EWMA, CCDC (OLS), IQR; `trend=False`; báo động hai phía tại ngưỡng danh định; bản chỉ một phía (giảm) |
| **Mới: baseline chuẩn hóa** (kiểu Hamunyela 2016) | CuSum và MoSum `trend=False` chạy trên chuỗi y − trung vị site cùng ngày (`common_shock`) |
| **Mới: danh sách BH** | p của K0, BH gộp mọi site, q ∈ {0,10; 0,20}. Báo cáo số thửa trong danh sách và FDP (PT có nhãn đầy đủ; cà phê chỉ có trên tập đã kiểm) |

## 3. Cấy tín hiệu (cả hai bộ)

- **Thửa nhận tín hiệu:**
  - cà phê: thửa hợp lệ có `review == stable_coffee` hoặc chưa bao giờ bị screen (`sample == ""`);
  - PT: thửa kept hợp lệ.
- **Lặp:** r = 0…19 (seed = r). Ở mỗi site chọn ngẫu nhiên m = max(1, round(0,05 × số thửa nhận của site)) thửa.
  Khởi điểm t₀ chọn đều trên các ngày giám sát thuộc hai phần ba đầu mùa. Cộng −δ vào NDVI ở mọi ngày giám sát quan
  sát được từ t₀ trở đi.
- δ ∈ {0,05; 0,10; 0,15; 0,20; 0,30}. Cà phê làm cho S24 và S25, PT cho một mùa.
- Dạng tín hiệu chính là **bước**. Dạng phụ là **giảm dần**: tuyến tính từ 0 tới −δ trong 90 ngày kể từ t₀, rồi giữ
  nguyên.
- **Tính lại:**
  - K4 @0,10 và K0 @0,10 trên toàn bộ dữ liệu đã cấy;
  - baseline: chỉ chạy lại trên các thửa đã cấy (vì bộ giám sát từng thửa độc lập với nhau).
- **Ngưỡng oracle cho baseline:** điểm là max |process|/boundary trong mùa. Đặt ngưỡng c trên điểm này tương
  đương với báo động trực tuyến khi |process| ≥ c·boundary lần đầu, nên vẫn là một bộ giám sát trực tuyến. Ngưỡng đặt theo từng lần lặp sao cho FA
  trên các thửa nhận không bị cấy bằng FA thực tế của K4 trong lần lặp đó. Cà phê tính có trọng số theo V.
  Kèm kết quả ở ngưỡng danh định.
- **Chỉ số:**
  - độ mạnh = tỷ lệ thửa đã cấy bị báo động vào hoặc sau t₀ (báo trước t₀ không tính là phát hiện);
  - độ trễ trung vị (ngày) trong số thửa phát hiện được;
  - FA trên các thửa không bị cấy.

## 4. Giả thuyết xác nhận và tiêu chí

| # | Giả thuyết | Tiêu chí |
|---|---|---|
| H1 | Chẩn đoán lặp lại trên PT | CuSum **hoặc** MoSum (danh định 0,05, `trend=False`) có cận dưới CI 97,5% của FA trên V_PT > 0,10. Bonferroni cho 2 phương pháp |
| H2 | Chuẩn hóa không gian chưa phải là hiệu chuẩn | CuSum hoặc MoSum chuẩn hóa có cận dưới CI 97,5% của FA > 0,10 trên PT **và** ở ít nhất một mùa cà phê |
| H3 | Ích lợi trên nhãn độc lập (không kém hơn, biên 0,10) | Trên PT, cận dưới CI 95% (bootstrap cụm theo ô) của hiệu số [độ nhạy K4 @0,10 trên E_PT − độ nhạy cao nhất của các baseline oracle ở cùng FA với K4] > −0,10. Baseline "cao nhất" chọn sau khi thấy kết quả, nên phép so sánh nghiêng về phía baseline |
| H4 | Độ mạnh khi cấy (không kém hơn, biên 0,10) | Ở δ = 0,15, dạng bước, cận dưới CI 95% của hiệu số [độ mạnh K4 @0,10 − độ mạnh cao nhất của baseline oracle] > −0,10, gộp 20 lần lặp, bootstrap cụm theo site. Phải đạt trên PT **và** trên cà phê (gộp S24, S25) |
| H5 | Đối xử đều với các thửa (bảo đảm từng thửa) | Trên PT, FA của K4 @0,10 trên V_PT theo tam phân vị diện tích: không tam phân vị nào có cận dưới CI 98,33% > α/(1−π̂_PT). Bonferroni cho 3 |

**Phân tích phụ cho H5:** hiệu số FA giữa tam phân vị nhỏ nhất và lớn nhất, có CI (kiểm trực tiếp tính hoán đổi
theo cỡ thửa). Cả ở mức tam phân vị, bảo đảm α/(1−π) chỉ đúng khi tính hoán đổi đúng trong từng tầng.

**Khoảng tin cậy:**
- PT: bootstrap cụm theo ô, 5000 lần, seed 0, percentile.
- Cà phê: bootstrap phân tầng như pilot.
- Độ mạnh khi cấy: bootstrap cụm theo site trên các lần lặp gộp.

**Quyết định:** kết quả nào cũng được viết.
- Trượt H1 hoặc H2: viết là chẩn đoán chỉ đúng với cà phê, hoặc chuẩn hóa đủ ở PT.
- Trượt H3 hoặc H4: báo cáo cái giá về độ nhạy của bảo đảm không cần nhãn.
- Trượt H5: báo cáo mức vi phạm tính hoán đổi theo cỡ thửa và thử Mondrian (exploratory).

## 5. Exploratory (khai báo trước)

- Báo động một phía của baseline.
- `trend=True`.
- K4b, K2, K0 @0,05.
- Độ nhạy PT theo cây đích năm 2023.
- FA theo site.
- Tam phân vị diện tích ở cà phê.
- Ngày phát hiện.
- Mondrian theo cỡ thửa.
- NDMI cho cà phê.
- Các δ khác 0,15.
- Dạng giảm dần.
- Tỷ lệ cấy 10% (chỉ ở δ = 0,15).
- Oracle khớp FA ở α/(1−π̂) thay vì ở FA của K4.
- Thời gian chạy.

## 6. Máy

CPU trên kylan, ≤ 4 luồng, lõi 20–27, `nice`. Kết quả ghi vào:
- `results/main_coffee.json`;
- `results/main_pt.json`;
- `results/inject_*.json`.
