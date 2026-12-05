# Frank–Wolfe tăng cường hướng và cơ chế chống kẹt biên

Thực nghiệm đánh giá hai đặc tính: giảm số vòng nhờ tăng cường hướng và tránh suy giảm bước đi khi bị cản biên. Bộ thử gồm 207 bài tổng quát, 18 bài theo số chiều và 10 bài tham chiếu về kẹt biên.

## 1. Ảnh hưởng của ngân sách vòng lặp

**3.000 là ngân sách vòng lặp, không phải số chiều n.** Giữ 207 bài cũ và tăng ngân sách lên 10.000, 30.000 vòng. Cả ba dùng cùng điểm đầu, L và phép chiếu; γ=1, hai bản TT2 dùng K=5, τ=0.9, δ=0.001. Đạt ngưỡng khi residual và FW gap chuẩn hóa đều ≤10⁻⁶; kiểm tra mỗi 25 vòng. Bước nhỏ không thay thế chứng nhận nghiệm.

Trên simplex, cả ba dùng cùng cách xử lý thành phần hướng trong sai số làm tròn. Cấu hình được giữ cố định khi so sánh các mốc ngân sách.

| Ngân sách | TT1 đạt /207 | TT2 đạt /207 | TT2 cải tiến đạt /207 |
|---:|---:|---:|---:|
| 3,000 | 123 | 131 | 131 |
| 10,000 | 132 | 135 | 135 |
| 30,000 | 142 | 144 | 144 |

![Ngân sách vòng lặp](images/ngan_sach.png)

Trên **142 bài cả ba cùng đạt ở ngân sách 30.000**, so sánh cùng tập bài:

| Trung vị | TT1 | TT2 | TT2 cải tiến |
|---|---:|---:|---:|
| Số vòng | 250 | 225 | 225 |
| Số lần gọi LMO | 250 | 451 | 451 |

Tỉ số số vòng TT2/TT1 theo trung bình nhân là **0.714**. TT2 dùng ít hơn trên 5% số vòng ở 73 bài, gần bằng ở 69 bài, nhiều hơn ở 0 bài. Số LMO được báo riêng vì một vòng truy đuổi hướng có thể tốn nhiều lần gọi LMO.

| Nhóm bài gốc | Đạt: TT1 / TT2 / cải tiến | Tỉ số vòng TT2/TT1 trên tập cùng đạt |
|---|---|---:|
| Hộp, affine xác định dương (15 bài) | 15 / 15 / 15 | 0.800 (15 bài) |
| Hộp, trường có xoáy (15 bài) | 15 / 15 / 15 | 0.642 (15 bài) |
| Hộp, nghiệm trên biên (15 bài) | 0 / 0 / 0 | — |
| Simplex, nghiệm trên biên (15 bài) | 0 / 0 / 0 | — |
| Phi tuyến dạng ví dụ 4.4 (3 bài) | 3 / 3 / 3 | 0.590 (3 bài) |
| Simplex dạng ví dụ 4.5 (3 bài) | 3 / 3 / 3 | 0.248 (3 bài) |

## 2. Khả năng mở rộng theo số chiều

Bổ sung 18 bài: hai họ có thành phần phản đối xứng trên hộp và simplex; n=100, 300, 1000, mỗi nhóm ba bộ hệ số/điểm đầu. Toán tử ba đường chéo được tính trực tiếp, L dùng cận giải tích hợp lệ, thống nhất cho cả ba. Không chọn tham số riêng cho từng thuật toán.

| Miền | n | Đạt: TT1 / TT2 / cải tiến (trên 3 bộ dữ liệu) | Số bài cả ba cùng đạt |
|---|---:|---|---:|
| Hộp | 100 | 3 / 3 / 3 | 3 |
| Hộp | 300 | 3 / 3 / 3 | 3 |
| Hộp | 1000 | 3 / 3 / 3 | 3 |
| Simplex | 100 | 3 / 3 / 3 | 3 |
| Simplex | 300 | 2 / 3 / 3 | 2 |
| Simplex | 1000 | 0 / 2 / 2 | 0 |

![Theo số chiều](images/quy_mo.png)

Các đường chỉ lấy những bài mà cả ba đạt ngưỡng trong cùng nhóm n. Ca chưa đạt vẫn có trong bảng và CSV, không được thay bằng một số vòng giả định để tính mức tăng tốc.

| Tổng hợp 18 bài | TT1 | TT2 | TT2 cải tiến |
|---|---:|---:|---:|
| Đạt ngưỡng ở 30.000 vòng | 14 | 17 | 17 |
| Trung vị số vòng trên 14 bài cùng đạt | 7038 | 2138 | 2138 |
| Trung vị số LMO trên 14 bài cùng đạt | 7038 | 10514 | 10514 |

Trên 14 bài cùng đạt, tỉ số số vòng TT2/TT1 là **0.319** (trung bình nhân), tương ứng giảm khoảng 68%. Đây là kết quả trên hai họ bổ sung có cấu trúc, không phải mức giảm bảo đảm cho mọi bài VI.

## 3. Kiểm thử cơ chế chống kẹt biên

Xét $U=\operatorname{conv}\{A=(0,1),B=(1,1),C=(-0.5,0)\}$, $G=(-\alpha,-1)$, $u_0=(-t_0/2,1-t_0)$; nghiệm là B. Quét toàn bộ α∈{0.05,0.1,0.2,0.3,0.4}, t₀∈{0.02,0.2}: 10 bài, không chỉ giữ các ca bản cải tiến thắng.

Bản mới so sánh $B(p)=\frac12\min\{\bar\theta(p),d(p)/(2L\|p\|^2)\}d(p)$: giữ boost khi không bị cản biên hoặc khi B(boost)≥B(FW); quay về FW khi cản biên làm B(boost)<B(FW).

**Đây là bộ tham chiếu công thức toán học, tách khỏi chạy nguyên thư viện float64:** Decimal 80 chữ số, tọa độ đẳng cự (x,s=1−y) để lưu khoảng cách biên rất nhỏ; phần dư truy đuổi được tính bằng phép chiếu vuông góc tương đương đại số trong 2D; thay ngưỡng tuyệt đối bằng kiểm tra dương. Cả ba dùng cùng phép toán và tham số. Ngưỡng ở đây là khoảng cách tuyệt đối tới B ≤10⁻⁶, tối đa 30.000 vòng.

| Đạt trên 10 bài tham chiếu | TT1 | TT2 | TT2 cải tiến |
|---|---:|---:|---:|
| Số bài | 10 | 5 | 10 |

![Quét kẹt biên](images/ket_bien.png)

Trong các ca TT2 không đạt, kiểm tra đồng thời sai số tới B, FW gap và khoảng cách tới cạnh trên. Bước giảm về rất nhỏ nhưng gap còn dương là dấu hiệu cần phân biệt với đã tìm được nghiệm. Vết hữu hạn này minh họa cơ chế, không thay thế chứng minh hội tụ/phân kỳ vô hạn. Ở float64, làm tròn và ngưỡng truy đuổi có thể giúp bản cũ tự thoát, nên không gộp các con số tham chiếu vào bảng 207 bài.

Với α=0.1, phân tích cục bộ cho hệ số co khoảng cách biên ≈0.116337 nhưng FW gap tại A vẫn là 0.1. Trong khi B(boost)→0, B(FW)→0.0025, nên cơ chế chọn lại FW sẽ được kích hoạt. Xem [phân tích cục bộ](Co_che_ket_bien.md) để phân biệt kẹt do cơ chế với chỉ thiếu ngân sách.

## 4. Bản cải tiến so với TT2 trên tập tổng quát

Trong 207 bài ở ngân sách 30.000: chỉ bản cải tiến đạt ở **0** bài; chỉ TT2 đạt ở **0** bài. Trên 144 bài cả hai đạt, tỉ số số vòng cải tiến/TT2 là **1.000** (trung bình nhân); 0 bài giảm hơn 5%, 144 bài gần bằng, 0 bài tăng hơn 5%. Có 42 bài kích hoạt quay về FW.

Tăng ngân sách làm rõ mức giảm số vòng của TT2 so với TT1. Bộ thử cản biên xác định tình huống mà cơ chế chọn lại FW duy trì tiến triển. Ưu thế chống kẹt này được phân biệt với mức giảm số vòng trên tập bài tổng quát.

## Dữ liệu

[Notebook](Ket_qua.ipynb) · [207 bài](data/ket_qua_207_bai.csv) · [18 bài theo số chiều](data/quy_mo_18_bai.csv) · [10 bài cản biên](data/ket_bien_10_bai.csv) · [Cấu hình, seed và mã sinh dữ liệu](data/protocol.json)

Các thử nghiệm dùng chung thư viện thuật toán hiện có. Lỗi làm tròn, dừng số học và hết ngân sách được giữ nguyên trong dữ liệu. Không có số liệu thời gian trong phần so sánh này.
