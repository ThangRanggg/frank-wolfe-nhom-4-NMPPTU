# So sánh ba thuật toán Frank–Wolfe

Thực nghiệm so sánh Frank–Wolfe một hướng, Frank–Wolfe tăng cường hướng và phiên bản bổ sung cơ chế chống kẹt biên. Các chỉ số đánh giá gồm số bài đạt ngưỡng, số vòng lặp và số lần gọi bài toán tối ưu tuyến tính (LMO).

## 1. Quy tắc chọn hướng

Với $d(p)=\langle-G(u),p\rangle$, dùng $B(p)=\tfrac12\hat\theta(p)d(p)$, trong đó $\hat\theta(p)=\min\{\bar\theta(p),d(p)/(2L\|p\|^2)\}$ và $\bar\theta$ là bước lớn nhất còn nằm trong miền.

| Tình huống | Quyết định của bản cải tiến |
|---|---|
| Boost không bị biên cắt bước | Giữ boost, như thuật toán 2 cũ |
| Boost bị cắt bước nhưng B(boost) ≥ B(FW) | Vẫn giữ boost |
| Boost bị cắt bước và B(boost) < B(FW) | Quay về FW |

Hướng boost thẳng hàng tốt nhưng có bước khả thi quá nhỏ được thay bằng FW khi cận giảm của FW lớn hơn. Các bước hiệu chỉnh và chiếu giữ nguyên.

## 2. Ví dụ trên miền tam giác

$U=\operatorname{conv}\{A=(0,1),B=(1,1),C=(-0.5,0)\}$, $G=(-0.1,-1)$, $u_0=(-0.1,0.8)$; nghiệm là $B$. Hướng boost kéo điểm lặp lên sát A, khiến bước biên giảm rất nhanh.

**Tại k=2:** bước biên boost ≈0.002829, trong khi bước lý tưởng ≈0.476957. **B(boost)≈0.001201 < B(FW)≈0.002614**, nên bản cải tiến chọn FW với bước ≈0.051071 và tiếp tục tiến dọc cạnh về phía B.

![Ví dụ tam giác](images/tam_giac.png)

*Minh họa dùng Decimal 100 chữ số và kiểm tra dương thay các ngưỡng tuyệt đối 1e−15/1e−30 trong truy đuổi hướng. Ở bản float64, ngưỡng số học có thể làm đổi hướng và giúp bản cũ thoát vùng kẹt.*

## 3. Kết quả trên 207 bài toán

Gồm miền hộp, simplex, hình cầu, tam giác và hình chóp; trường tuyến tính, phi tuyến, có xoáy và nghiệm trên biên. Chọn **một cấu hình thống nhất**: γ=1; hai bản thuật toán 2 dùng K=5, τ=0.9, δ=0.001. Giới hạn 3.000 vòng; đạt ngưỡng khi cả residual chuẩn hóa và FW gap chuẩn hóa ≤10⁻⁶. Bước nhỏ không được coi là đã tìm được nghiệm.

| Trạng thái cuối | Thuật toán 1 | Thuật toán 2 | Thuật toán 2 cải tiến |
|---|---:|---:|---:|
| Đạt ngưỡng / 207 | 114 | 119 | 124 |
| Hết 3.000 vòng, chưa đạt | 62 | 56 | 58 |
| Dừng số học, chưa đạt | 31 | 32 | 25 |

### Chi phí trên 113 bài mà cả ba cùng đạt ngưỡng

Số vòng và số lần gọi LMO được so sánh trên cùng tập bài, tại cùng ngưỡng dừng.

| Chỉ số trung vị | Thuật toán 1 | Thuật toán 2 | Thuật toán 2 cải tiến |
|---|---:|---:|---:|
| Số vòng | 150 | 100 | 100 |
| Số lần gọi LMO | 150 | 260 | 260 |

![So sánh ba thuật toán](images/so_sanh_207.png)

Hai bản thuật toán 2 giảm số vòng nhưng cần thêm LMO để tổng hợp hướng. Trung bình nhân tỉ số số vòng so với thuật toán 1 là **0.776** và **0.776**, tương ứng giảm khoảng 22%. Số vòng và số LMO là hai chỉ số khác nhau; giảm số vòng không đồng nghĩa giảm mọi chi phí tính toán.

## 4. Kết quả theo nhóm bài toán

| Nhóm bài | Số bài trong bộ 207 | Số bài đạt: TT1 / TT2 / cải tiến | Trung vị số vòng trên tập cả ba cùng đạt |
|---|---:|---|---|
| Hộp, trường có xoáy | 15 | 13 / 15 / 15 | 140 / 90 / 90 (13 bài) |
| Hộp, phi tuyến | 15 | 15 / 15 / 15 | 90 / 80 / 80 (15 bài) |
| Hình cầu, trường có xoáy | 15 | 15 / 15 / 15 | 110 / 110 / 110 (15 bài) |
| Phi tuyến dạng ví dụ 4.4 | 3 | 3 / 3 / 3 | 2440 / 1460 / 1460 (3 bài) |
| Simplex dạng ví dụ 4.5 | 3 | 1 / 2 / 2 | 2230 / 530 / 530 (1 bài) |

- **TT2 so với TT1:** giảm số vòng rõ ở một số bài có xoáy, phi tuyến và simplex; trên hình cầu có thể gần như không khác.
- **Bản cải tiến so với TT2:** thay đổi chủ yếu ở bước bị cản biên; phần lớn các bài còn lại có số vòng giống hoặc gần nhau.
- **Ảnh hưởng số học:** năm ca bản cải tiến đạt thêm đều thuộc simplex. Sau xử lý làm tròn bước biên với cùng cấu hình, hai bản TT2 cùng đạt 27/48 bài simplex. Khác biệt này chưa đủ để khẳng định ưu thế hội tụ tổng quát.

Bảng trên trình bày một số nhóm tiêu biểu; CSV giữ đầy đủ 207 bài, kể cả các ca chưa đạt. Hết ngân sách hoặc dừng do số học không phải bằng chứng phân kỳ.

## 5. Nhận xét

1. **Thuật toán 1:** mỗi vòng đơn giản, chi phí thấp; có thể cần nhiều vòng hơn.
2. **Thuật toán 2:** tăng cường hướng giúp giảm số vòng ở nhiều trường hợp, đổi lại cần thêm các lần gọi LMO.
3. **Thuật toán 2 cải tiến:** quay về FW khi cản biên làm cận giảm của boost nhỏ hơn FW. Khi không cần can thiệp, số vòng gần như giữ nguyên so với TT2.

[Notebook](Ket_qua.ipynb) · [Kết quả đầy đủ 207 bài](data/ket_qua_207_bai.csv)
