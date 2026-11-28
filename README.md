# Thực nghiệm Frank–Wolfe

Mỗi ví dụ trong bài báo có một thư mục riêng.

| Ví dụ | Notebook | Ghi chú |
|---|---|---|
| 4.1 · Thuật toán 1 trên hình hộp hai chiều | [Code và kết quả](vi-du-4-1/vi-du-4-1.ipynb) | [Phép tính từng bước](vi-du-4-1/ghi-chu.md) |

Mở notebook bằng Jupyter hoặc VS Code. Các ô dùng NumPy và Matplotlib. Kết quả đã lưu trong notebook.

## Ví dụ 4.2

So sánh Thuật toán 1, Konnov minh họa và Extragradient tại bốn kích thước của Bảng 1. Notebook minh họa vòng đầu của cả ba phương pháp trên cùng hình chữ nhật hai chiều và hai đồ thị hội tụ ở n = 500. [Mở notebook](vi-du-4-2/vi-du-4-2.ipynb)

> [!IMPORTANT]
> **Konnov đạt ngưỡng sai số nhưng số vòng khác Bảng 1.** Bản Python dùng quy tắc tìm bước lùi và phép chiếu Euclid lên hộp. Cách cài đặt cụ thể của tác giả cho Bảng 1 chưa được xác nhận, nên các số vòng dưới đây là kết quả của bản minh họa. Thuật toán 1 và Extragradient khớp số vòng và sai số cuối sau làm tròn ở cả bốn kích thước.

| Số chiều | Konnov trong notebook | Konnov trong Bảng 1 |
|---:|---:|---:|
| 100 | 33 | 12 |
| 200 | 32 | 12 |
| 500 | 36 | 12 |
| 1000 | 36 | 13 |

### Hình động vòng đầu ở n = 2

![Vòng lặp đầu của ba phương pháp](vi-du-4-2/vong-dau.gif)

[Mở GIF riêng](vi-du-4-2/vong-dau.gif)
